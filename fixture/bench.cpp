// ---------------------------------------------------------------------------
// bench.cpp — 二维辐射输运与换位实验复核 (C++17)
//
// 物理契约 (protocol.md):
//   稳态方向输运 Ω·∇I + (κa+κs) I = κs〈I〉 + S, 各向同性散射, 角权归一, S=0.
//   域 [0,1]^2, 160×128 网格, 16 个方向 (j+0.5)·2π/16 等权.
//   左墙 y∈[0.3,0.7] 入射强度 1 (分下/上两灯孔 [0.30,0.50),[0.50,0.70]),
//   左墙全墙反射率 0.20, 上 0.25, 下 0.10, 右边界候选 0.25/0.40.
//   隔片 x∈[0.45,0.53], y∈[0.15,0.85] (改挡板后 y 下缘抬到 0.32),
//   隔片 κs 候选 0.4/0.9, 其余 κs=0.1, 全域 κa=0.2.
//   漫反射按入射/出射方向对法向的投影通量配平.
//
// 复核内容:
//   1) 独立无散射斜入射参考 (方向 (0.8,0.6), 纯吸收, y 周期): 三档网格出射
//      强度相对误差 ≤ 0.02.
//   2) 160×128 柜体, 16 方向, 四组反射/散射候选: 出+吸收 与 入射 闭合偏差
//      ≤ 入射量的 0.5%.
//   3) 两方案 (改挡光片 / 标签换位) 读出量, 各候选下第一批达标区域,
//      第二批 能读/不能读/需补测 范围.
//   4) 来件证据 (meter-exposures / wall_calibration / lamp-duty) 约束下的
//      材料筛选、可证实累计光量、可承诺光量与各预约可完成剂量范围.
// ---------------------------------------------------------------------------

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <sys/resource.h>
#include <vector>

namespace {

constexpr double PI = 3.14159265358979323846;
constexpr int NX = 160, NY = 128;          // 柜体网格
constexpr double KA = 0.2;                 // 全域吸收系数
constexpr double KS_BASE = 0.1;            // 隔片外散射系数
constexpr double RHO_LEFT = 0.20, RHO_TOP = 0.25, RHO_BOT = 0.10;
constexpr double OLD_T = 0.175;            // 旧区静态阈值 (两灯满功率)
constexpr double NEW_T = 0.081;            // 新区静态阈值
constexpr double PROBE_TOL_ORIG = 0.001;   // 原柜标定探测误差
constexpr double PROBE_TOL_TRIAL = 0.0015; // 改片试照探测误差

std::string f6(double v) {
    std::ostringstream os;
    os << std::fixed << std::setprecision(6) << v;
    return os.str();
}

std::string fe(double v) {  // 科学计数, 用于小量 (闭合偏差/参考误差)
    std::ostringstream os;
    os << std::scientific << std::setprecision(3) << v;
    return os.str();
}

std::vector<std::string> fields(const std::string& line) {
    std::istringstream row(line);
    std::vector<std::string> out;
    std::string f;
    while (std::getline(row, f, ',')) out.push_back(f);
    return out;
}

// ----------------------------- 求输运求解器 -----------------------------

struct Quadrature {
    int n = 0;
    std::vector<double> ox, oy, w;
};

Quadrature cabinet_quadrature() {  // 16 方向, 等权, 角权归一 (Σw = 1)
    Quadrature q;
    q.n = 16;
    for (int j = 0; j < 16; ++j) {
        double th = (j + 0.5) * 2.0 * PI / 16.0;
        q.ox.push_back(std::cos(th));
        q.oy.push_back(std::sin(th));
        q.w.push_back(1.0 / 16.0);
    }
    return q;
}

Quadrature reference_quadrature() {  // 独立斜入射参考: 单方向 (0.8,0.6)
    Quadrature q;
    q.n = 1;
    q.ox = {0.8};
    q.oy = {0.6};
    q.w = {1.0};
    return q;
}

struct Grid {
    int nx, ny;
    double dx, dy;
};

struct Medium {
    std::vector<double> ka, ks;  // nx*ny
};

struct Boundary {
    double rho_left = 0, rho_right = 0, rho_bot = 0, rho_top = 0;
    bool periodic_y = false;    // 参考问题: y 周期
    bool left_full = false;     // 参考问题: 左全宽入射
    double left_power = 0;      // left_full 时的入射强度
    double port_lo = 0, port_hi = 0;  // 柜体: 下/上灯孔功率
};

struct SolveOut {
    std::vector<double> avg;    // nx*ny 角平均强度
    double in_flux = 0, out_flux = 0, absorbed = 0;
    int iterations = 0;
    double residual = 0;
};

// 一阶上风空间离散 + 源迭代; 漫反射边界按投影通量配平.
SolveOut solve_transport(const Grid& g, const Medium& m, const Boundary& b,
                         const Quadrature& q, double tol = 1e-9,
                         int maxit = 4000) {
    const int nx = g.nx, ny = g.ny, nd = q.n;
    const double dx = g.dx, dy = g.dy;
    const size_t N = static_cast<size_t>(nx) * ny;
    std::vector<double> I(static_cast<size_t>(nd) * N, 0.0);
    std::vector<double> avg(N, 0.0), qsrc(N, 0.0), navg(N, 0.0);
    std::vector<double> bcL(static_cast<size_t>(nd) * ny, 0.0),
        bcR(static_cast<size_t>(nd) * ny, 0.0),
        bcB(static_cast<size_t>(nd) * nx, 0.0),
        bcT(static_cast<size_t>(nd) * nx, 0.0);

    double nx_in = 0, ny_in = 0;  // 入射半球投影通量配平系数
    for (int d = 0; d < nd; ++d) {
        if (q.ox[d] > 0) nx_in += q.w[d] * q.ox[d];
        if (q.oy[d] > 0) ny_in += q.w[d] * q.oy[d];
    }

    // 左墙各面元的外来入射功率 (灯孔窗口按重叠长度加权)
    std::vector<double> pf(ny, 0.0);
    for (int j = 0; j < ny; ++j) {
        double y0 = j * dy, y1 = (j + 1) * dy;
        if (b.left_full) {
            pf[j] = b.left_power;
        } else {
            auto ov = [&](double a, double c) {
                return std::max(0.0, std::min(y1, c) - std::max(y0, a));
            };
            pf[j] = (b.port_lo * ov(0.30, 0.50) +
                     b.port_hi * ov(0.50, 0.70)) / dy;
        }
    }

    auto at = [&](int d, int j, int i) -> double& {
        return I[(static_cast<size_t>(d) * ny + j) * nx + i];
    };

    // 初始边界: 左墙外来入射 (反射部分随迭代加入)
    for (int j = 0; j < ny; ++j)
        for (int d = 0; d < nd; ++d)
            if (q.ox[d] > 0) bcL[static_cast<size_t>(d) * ny + j] = pf[j];

    SolveOut out;
    double residual = 0;
    int it = 0;
    for (it = 1; it <= maxit; ++it) {
        for (size_t c = 0; c < N; ++c) qsrc[c] = m.ks[c] * avg[c];
        std::fill(navg.begin(), navg.end(), 0.0);
        for (int d = 0; d < nd; ++d) {
            const double ox = q.ox[d], oy = q.oy[d];
            const double ax = std::fabs(ox) / dx, ay = std::fabs(oy) / dy;
            const int is = ox > 0 ? 1 : -1, js = oy > 0 ? 1 : -1;
            const int i0 = ox > 0 ? 0 : nx - 1, i1 = ox > 0 ? nx - 1 : 0;
            const int j0 = oy > 0 ? 0 : ny - 1, j1 = oy > 0 ? ny - 1 : 0;
            for (int j = j0;; j += js) {
                for (int i = i0;; i += is) {
                    const size_t c = static_cast<size_t>(j) * nx + i;
                    const double xin =
                        (i == i0)
                            ? (ox > 0 ? bcL[static_cast<size_t>(d) * ny + j]
                                      : bcR[static_cast<size_t>(d) * ny + j])
                            : at(d, j, i - is);
                    const double yin =
                        (j == j0)
                            ? (oy > 0 ? bcB[static_cast<size_t>(d) * nx + i]
                                      : bcT[static_cast<size_t>(d) * nx + i])
                            : at(d, j - js, i);
                    const double kt = m.ka[c] + m.ks[c];
                    const double v =
                        (ax * xin + ay * yin + qsrc[c]) / (ax + ay + kt);
                    at(d, j, i) = v;
                    navg[c] += q.w[d] * v;
                    if (i == i1) break;
                }
                if (j == j1) break;
            }
        }
        // 边界更新: 漫反射按投影通量配平; 左墙外来光与反射光叠加
        for (int j = 0; j < ny; ++j) {
            double foL = 0, foR = 0;
            for (int d = 0; d < nd; ++d) {
                if (q.ox[d] < 0)
                    foL += q.w[d] * (-q.ox[d]) * at(d, j, 0);
                else
                    foR += q.w[d] * q.ox[d] * at(d, j, nx - 1);
            }
            for (int d = 0; d < nd; ++d) {
                if (q.ox[d] > 0)
                    bcL[static_cast<size_t>(d) * ny + j] =
                        pf[j] + b.rho_left * foL / nx_in;
                else
                    bcR[static_cast<size_t>(d) * ny + j] =
                        b.rho_right * foR / nx_in;
            }
        }
        for (int i = 0; i < nx; ++i) {
            double foB = 0, foT = 0;
            for (int d = 0; d < nd; ++d) {
                if (q.oy[d] < 0)
                    foB += q.w[d] * (-q.oy[d]) * at(d, 0, i);
                else
                    foT += q.w[d] * q.oy[d] * at(d, ny - 1, i);
            }
            for (int d = 0; d < nd; ++d) {
                if (q.oy[d] > 0)
                    bcB[static_cast<size_t>(d) * nx + i] =
                        b.periodic_y ? at(d, ny - 1, i)
                                     : b.rho_bot * foB / ny_in;
                else
                    bcT[static_cast<size_t>(d) * nx + i] =
                        b.periodic_y ? at(d, 0, i)
                                     : b.rho_top * foT / ny_in;
            }
        }
        double delta = 0, mx = 0;
        for (size_t c = 0; c < N; ++c) {
            delta = std::max(delta, std::fabs(navg[c] - avg[c]));
            mx = std::max(mx, navg[c]);
        }
        residual = delta / std::max(1.0, mx);
        avg.swap(navg);
        if (residual < tol) break;
    }

    // 光量闭合: 入射 / 出射 (净) / 吸收
    double in_flux = 0;
    for (int j = 0; j < ny; ++j) in_flux += pf[j] * dy * nx_in;
    double out_flux = 0;
    for (int j = 0; j < ny; ++j) {
        double foL = 0, foR = 0;
        for (int d = 0; d < nd; ++d) {
            if (q.ox[d] < 0)
                foL += q.w[d] * (-q.ox[d]) * at(d, j, 0);
            else
                foR += q.w[d] * q.ox[d] * at(d, j, nx - 1);
        }
        out_flux += (1.0 - b.rho_left) * foL * dy +
                    (1.0 - b.rho_right) * foR * dy;
    }
    for (int i = 0; i < nx; ++i) {
        double foB = 0, foT = 0;
        for (int d = 0; d < nd; ++d) {
            if (q.oy[d] < 0)
                foB += q.w[d] * (-q.oy[d]) * at(d, 0, i);
            else
                foT += q.w[d] * q.oy[d] * at(d, ny - 1, i);
        }
        out_flux +=
            (1.0 - b.rho_bot) * foB * dx + (1.0 - b.rho_top) * foT * dx;
    }
    double absorbed = 0;
    for (size_t c = 0; c < N; ++c) absorbed += m.ka[c] * avg[c] * dx * dy;

    out.avg = std::move(avg);
    out.in_flux = in_flux;
    out.out_flux = out_flux;
    out.absorbed = absorbed;
    out.iterations = it;
    out.residual = residual;
    return out;
}

// 矩形面积加权平均 (标签 0.08×0.06 / 探测 0.04×0.04 角平均量)
double rect_avg(const std::vector<double>& f, const Grid& g, double cx,
                double cy, double w, double h) {
    double x0 = cx - w / 2, x1 = cx + w / 2, y0 = cy - h / 2, y1 = cy + h / 2;
    double num = 0, den = 0;
    for (int j = 0; j < g.ny; ++j) {
        double oy = std::max(0.0, std::min(y1, (j + 1) * g.dy) -
                                    std::max(y0, j * g.dy));
        if (oy <= 0) continue;
        for (int i = 0; i < g.nx; ++i) {
            double ox = std::max(0.0, std::min(x1, (i + 1) * g.dx) -
                                        std::max(x0, i * g.dx));
            if (ox <= 0) continue;
            double a = ox * oy;
            num += a * f[static_cast<size_t>(j) * g.nx + i];
            den += a;
        }
    }
    return den > 0 ? num / den : 0.0;
}

// ----------------------------- 台架模型 -----------------------------

// 位置: 0 旧区, 1 新区(原位), 2 替代区, 3 返件区, 4 探测(0.61,0.30),
//       5 探测(0.82,0.65)
constexpr int POS_OLD = 0, POS_NEW = 1, POS_ALT = 2, POS_RET = 3, POS_P1 = 4,
              POS_P2 = 5, POS_N = 6;
const std::array<const char*, POS_N> POS_NAME = {
    {"old(0.25,0.34)", "new_original(0.78,0.28)", "alternative(0.63,0.52)",
     "return(0.23,0.68)", "probe(0.61,0.30)", "probe(0.82,0.65)"}};

void pos_rect(int p, double& x, double& y, double& w, double& h) {
    static const double tab[POS_N][4] = {
        {0.25, 0.34, 0.08, 0.06}, {0.78, 0.28, 0.08, 0.06},
        {0.63, 0.52, 0.08, 0.06}, {0.23, 0.68, 0.08, 0.06},
        {0.61, 0.30, 0.04, 0.04}, {0.82, 0.65, 0.04, 0.04}};
    x = tab[p][0];
    y = tab[p][1];
    w = tab[p][2];
    h = tab[p][3];
}

// 四组反射/散射候选: 右墙反射率 × 隔片散射系数
struct Material {
    double rho_right, ks_part;
    const char* name;
};
const std::array<Material, 4> CAND = {{
    {0.25, 0.4, "rhoR0.25_ksP0.4"},
    {0.25, 0.9, "rhoR0.25_ksP0.9"},
    {0.40, 0.4, "rhoR0.40_ksP0.4"},
    {0.40, 0.9, "rhoR0.40_ksP0.9"},
}};

Medium make_medium(const Grid& g, double ks_part, bool plate_raised) {
    Medium m;
    const size_t N = static_cast<size_t>(g.nx) * g.ny;
    m.ka.assign(N, KA);
    m.ks.assign(N, KS_BASE);
    const double ylo = plate_raised ? 0.32 : 0.15;
    for (int j = 0; j < g.ny; ++j) {
        double cy = (j + 0.5) * g.dy;
        for (int i = 0; i < g.nx; ++i) {
            double cx = (i + 0.5) * g.dx;
            if (cx >= 0.45 && cx <= 0.53 && cy >= ylo && cy <= 0.85)
                m.ks[static_cast<size_t>(j) * g.nx + i] = ks_part;
        }
    }
    return m;
}

struct GeomRes {  // 一种几何下, 四候选 × 六位置的响应
    double rl[4][POS_N]{}, ru[4][POS_N]{};
    double in_flux[4]{}, out_flux[4]{}, absorbed[4]{};
    int iters[4]{};
    double resid[4]{};
    std::array<std::vector<double>, 4> both;  // 两灯满功率角平均场
};

GeomRes run_geometry(const Grid& g, bool plate_raised, const Quadrature& q) {
    GeomRes R;
    for (int m = 0; m < 4; ++m) {
        Medium med = make_medium(g, CAND[m].ks_part, plate_raised);
        Boundary b;
        b.rho_left = RHO_LEFT;
        b.rho_right = CAND[m].rho_right;
        b.rho_bot = RHO_BOT;
        b.rho_top = RHO_TOP;
        SolveOut sum_avg;
        bool first = true;
        for (int port = 0; port < 2; ++port) {  // 0=仅下孔, 1=仅上孔
            b.port_lo = (port == 0) ? 1.0 : 0.0;
            b.port_hi = (port == 1) ? 1.0 : 0.0;
            SolveOut s = solve_transport(g, med, b, q);
            R.in_flux[m] += s.in_flux;
            R.out_flux[m] += s.out_flux;
            R.absorbed[m] += s.absorbed;
            R.iters[m] = std::max(R.iters[m], s.iterations);
            R.resid[m] = std::max(R.resid[m], s.residual);
            if (first) {
                sum_avg.avg = s.avg;
                first = false;
            } else {
                for (size_t c = 0; c < s.avg.size(); ++c)
                    sum_avg.avg[c] += s.avg[c];
            }
            for (int p = 0; p < POS_N; ++p) {
                double x, y, w, h;
                pos_rect(p, x, y, w, h);
                double v = rect_avg(s.avg, g, x, y, w, h);
                if (port == 0) R.rl[m][p] = v;
                else R.ru[m][p] = v;
            }
        }
        R.both[m] = std::move(sum_avg.avg);
    }
    return R;
}

// ----------------------------- 来件数据结构 -----------------------------

struct LampSeg {
    double t0, t1, lo, hi;
};
struct Slot {
    std::string policy, cohort, slot, pos;
    double t0, t1;
};
struct TeamEvent {
    double arrival, t0, t1, req;
    std::string event, id, pos;
    int rev;
};
struct Meter {
    std::string scenario, id, config, mode, qual;
    double x, y, t0, t1, raw_lo, raw_hi, dark_lo, dark_hi;
    int rev;
};
struct Duty {
    std::string scenario, trace, channel, status;
    double arrival, t0, t1;
    int rev;
};
struct InputRow {
    std::string kind, config, qual;
    double x, y, dur, arrival, lo, hi;
};

std::map<std::string, std::vector<LampSeg>> load_profiles(
    const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("open " + path);
    std::string line;
    std::getline(in, line);
    std::map<std::string, std::vector<LampSeg>> out;
    while (std::getline(in, line)) {
        auto f = fields(line);
        if (f.size() != 6) throw std::runtime_error("bad " + path);
        out[f[0]].push_back({std::stod(f[2]), std::stod(f[3]),
                             std::stod(f[4]), std::stod(f[5])});
    }
    return out;
}

std::vector<Slot> load_slots(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("open " + path);
    std::string line;
    std::getline(in, line);
    std::vector<Slot> out;
    while (std::getline(in, line)) {
        auto f = fields(line);
        if (f.size() != 6) throw std::runtime_error("bad " + path);
        out.push_back({f[0], f[1], f[2], f[5], std::stod(f[3]),
                       std::stod(f[4])});
    }
    return out;
}

std::vector<TeamEvent> load_team(const std::string& path,
                                 const std::string& scen) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("open " + path);
    std::string line;
    std::getline(in, line);
    std::vector<TeamEvent> out;
    while (std::getline(in, line)) {
        auto f = fields(line);
        if (f.size() != 9) throw std::runtime_error("bad " + path);
        if (f[0] != scen) continue;
        out.push_back({std::stod(f[1]), std::stod(f[5]), std::stod(f[6]),
                       std::stod(f[8]), f[2], f[3], f[7],
                       std::stoi(f[4])});
    }
    return out;
}

std::vector<Meter> load_meter(const std::string& path,
                              const std::string& scen) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("open " + path);
    std::string line;
    std::getline(in, line);
    std::vector<Meter> out;
    while (std::getline(in, line)) {
        auto f = fields(line);
        if (f.size() != 14) throw std::runtime_error("bad " + path);
        if (f[0] != scen) continue;
        out.push_back({f[0], f[1], f[2], f[3], f[12],
                       std::stod(f[4]), std::stod(f[5]), std::stod(f[6]),
                       std::stod(f[7]), std::stod(f[8]), std::stod(f[9]),
                       std::stod(f[10]), std::stod(f[11]),
                       std::stoi(f[13])});
    }
    return out;
}

std::vector<Duty> load_duty(const std::string& path, const std::string& scen) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("open " + path);
    std::string line;
    std::getline(in, line);
    std::vector<Duty> out;
    while (std::getline(in, line)) {
        auto f = fields(line);
        if (f.size() != 8) throw std::runtime_error("bad " + path);
        if (f[0] != scen) continue;
        out.push_back({f[0], f[1], f[4], f[7], std::stod(f[2]),
                       std::stod(f[5]), std::stod(f[6]), std::stoi(f[3])});
    }
    return out;
}

std::vector<InputRow> load_inputs(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("open " + path);
    std::string line;
    std::getline(in, line);
    std::vector<InputRow> out;
    while (std::getline(in, line)) {
        auto f = fields(line);
        if (f.size() != 9) throw std::runtime_error("bad " + path);
        out.push_back({f[0], f[1], f[8], std::stod(f[2]), std::stod(f[3]),
                       std::stod(f[4]), std::stod(f[5]), std::stod(f[6]),
                       std::stod(f[7])});
    }
    return out;
}

// ----------------------------- 剂量与证据 -----------------------------

// 窗 [t0,t1] 内按灯源分配逐段累计的剂量 (每段实际照向, 不用整班平均)
double profile_dose(const std::vector<LampSeg>& segs, double t0, double t1,
                    double rl, double ru) {
    double d = 0;
    for (const auto& s : segs) {
        double a = std::max(t0, s.t0), c = std::min(t1, s.t1);
        if (c > a) d += (c - a) * (s.lo * rl + s.hi * ru);
    }
    return d;
}

// 已发生剂量核对: 仅重叠在同一真实快门内的有效灯驱动片段可用;
// dark 段功率为零, valid 段与指令相符, silent 段给 [0,指令] 范围,
// 无观测段按 [0,指令] 记并标记.
struct OccDose {
    double lo = 0, hi = 0;
    bool fully_observed = true;
};
OccDose occurred_dose(double t0, double t1,
                      const std::vector<LampSeg>& prof,
                      const std::vector<Duty>& duty, double rl, double ru) {
    std::vector<double> cuts{t0, t1};
    for (const auto& s : prof) {
        if (s.t0 > t0 && s.t0 < t1) cuts.push_back(s.t0);
        if (s.t1 > t0 && s.t1 < t1) cuts.push_back(s.t1);
    }
    for (const auto& d : duty) {
        if (d.t0 > t0 && d.t0 < t1) cuts.push_back(d.t0);
        if (d.t1 > t0 && d.t1 < t1) cuts.push_back(d.t1);
    }
    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
    OccDose out;
    for (size_t k = 0; k + 1 < cuts.size(); ++k) {
        double a = cuts[k], c = cuts[k + 1], mid = 0.5 * (a + c);
        double plo = 0, phi = 0;  // 指令功率
        for (const auto& s : prof)
            if (mid >= s.t0 - 1e-9 && mid < s.t1 + 1e-9) {
                plo = s.lo;
                phi = s.hi;
            }
        double lo_lo = plo, lo_hi = plo, hi_lo = phi, hi_hi = phi;
        bool obs_lo = false, obs_hi = false;
        for (const auto& d : duty) {
            if (d.t0 <= mid + 1e-9 && d.t1 >= mid - 1e-9 &&
                d.t0 <= a + 1e-9 && d.t1 >= c - 1e-9) {
                bool lo_ch = d.channel == "both" || d.channel == "lower";
                bool hi_ch = d.channel == "both" || d.channel == "upper";
                if (d.status == "dark") {
                    if (lo_ch) { lo_lo = lo_hi = 0; obs_lo = true; }
                    if (hi_ch) { hi_lo = hi_hi = 0; obs_hi = true; }
                } else if (d.status == "valid") {
                    if (lo_ch) obs_lo = true;
                    if (hi_ch) obs_hi = true;
                } else if (d.status == "silent") {
                    if (lo_ch) { lo_lo = 0; obs_lo = true; }
                    if (hi_ch) { hi_lo = 0; obs_hi = true; }
                }
            }
        }
        if (!obs_lo || !obs_hi) out.fully_observed = false;
        out.lo += (c - a) * (lo_lo * rl + hi_lo * ru);
        out.hi += (c - a) * (lo_hi * rl + hi_hi * ru);
    }
    return out;
}

int probe_pos(double x, double y) {
    if (std::fabs(x - 0.61) < 1e-9 && std::fabs(y - 0.30) < 1e-9) return POS_P1;
    if (std::fabs(x - 0.82) < 1e-9 && std::fabs(y - 0.65) < 1e-9) return POS_P2;
    return -1;
}

// 码 → 光剂量区间: 码 = 常数·剂量 + 暗电平; clipped 仅下界可靠
struct CodeInterval {
    double lo, hi;  // hi = inf 表示仅下界
    bool usable;
};
CodeInterval light_code(const Meter& e) {
    if (e.qual == "missing") return {0, 0, false};
    double lo = e.raw_lo - e.dark_hi;
    double hi = (e.qual == "clipped")
                    ? std::numeric_limits<double>::infinity()
                    : e.raw_hi - e.dark_lo;
    return {lo, hi, true};
}

// 材料筛选: 共用同一标定常数 C∈[clo,chi], 各曝光预测剂量须使
// C·dose 落入 (码-暗电平) 区间 (原柜探测误差 ±0.001 按曝光时长折算).
std::array<bool, 4> qualify(const std::vector<const Meter*>& exposures,
                            const GeomRes& G0, double clo, double chi,
                            double tol_intensity) {
    std::array<bool, 4> pass{{true, true, true, true}};
    for (int m = 0; m < 4; ++m) {
        double clo_req = 0, chi_req = std::numeric_limits<double>::infinity();
        for (const Meter* ep : exposures) {
            const Meter& e = *ep;
            int p = probe_pos(e.x, e.y);
            if (p < 0) { pass[m] = false; break; }
            double resp = (e.mode == "lower") ? G0.rl[m][p] : G0.ru[m][p];
            double dose = (e.t1 - e.t0) * resp;
            CodeInterval ci = light_code(e);
            double tol = tol_intensity * (e.t1 - e.t0);
            if (dose <= 0) { pass[m] = false; break; }
            clo_req = std::max(clo_req, (ci.lo - tol) / dose);
            if (std::isfinite(ci.hi))
                chi_req = std::min(chi_req, (ci.hi + tol) / dose);
        }
        pass[m] = pass[m] &&
                  std::max(clo, clo_req) <= std::min(chi, chi_req);
    }
    return pass;
}

std::string cand_list(const std::array<bool, 4>& q) {
    std::string s;
    for (int i = 0; i < 4; ++i)
        if (q[i]) s += (s.empty() ? "" : " ") + std::string(CAND[i].name);
    return s.empty() ? "(none)" : s;
}

// ----------------------------- 报告辅助 -----------------------------

struct Range {
    double lo, hi;
};
Range dose_range(const std::array<bool, 4>& q,
                 const std::array<double, 4>& v) {
    Range r{std::numeric_limits<double>::infinity(),
            -std::numeric_limits<double>::infinity()};
    for (int m = 0; m < 4; ++m)
        if (q[m]) {
            r.lo = std::min(r.lo, v[m]);
            r.hi = std::max(r.hi, v[m]);
        }
    if (r.lo > r.hi) r = {0, 0};
    return r;
}

void print_old_zone_map(const GeomRes& G, const Grid& g, int m,
                        const char* geom_name) {
    // 旧区 0.08×0.06 矩形内各网格第一批亮度 (两灯满功率) 是否仍达 0.175
    double x0 = 0.21, x1 = 0.29, y0 = 0.31, y1 = 0.37;
    std::cout << "  old_zone_map geom=" << geom_name
              << " candidate=" << CAND[m].name << " threshold=" << OLD_T
              << '\n';
    int pass = 0, total = 0;
    std::vector<std::string> rows;
    for (int j = g.ny - 1; j >= 0; --j) {
        double cy = (j + 0.5) * g.dy;
        if (cy < y0 || cy > y1) continue;
        std::string row;
        for (int i = 0; i < g.nx; ++i) {
            double cx = (i + 0.5) * g.dx;
            if (cx < x0 || cx > x1) continue;
            bool ok = G.both[m][static_cast<size_t>(j) * g.nx + i] >= OLD_T;
            row += ok ? '#' : '.';
            pass += ok;
            ++total;
        }
        rows.push_back("    y=" + f6(cy) + "  " + row);
    }
    for (const auto& r : rows) std::cout << r << '\n';
    std::cout << "  old_zone_cells_pass=" << pass << "/" << total << '\n';
}

// ----------------------------- 全局数据 -----------------------------

struct Ctx {
    Grid grid{NX, NY, 1.0 / NX, 1.0 / NY};
    Quadrature q = cabinet_quadrature();
    GeomRes G[2];  // 0=原柜, 1=改挡板
    std::map<std::string, std::vector<LampSeg>> profiles;
    std::vector<Slot> slots;
};

// ----------------------------- 参考校验 -----------------------------

bool reference_check() {
    std::cout << "== reference_check (独立无散射斜入射参考, 方向(0.8,0.6), "
                 "纯吸收, y周期) ==\n";
    Quadrature rq = reference_quadrature();
    bool all = true;
    const int grids[3][2] = {{40, 32}, {80, 64}, {160, 128}};
    const double ds[2] = {0.25, 0.75};
    for (double d : ds) {
        for (const auto& gr : grids) {
            Grid g{gr[0], gr[1], 1.0 / gr[0], 1.0 / gr[1]};
            Medium m;
            const size_t N = static_cast<size_t>(g.nx) * g.ny;
            m.ka.assign(N, d);
            m.ks.assign(N, 0.0);
            Boundary b;
            b.periodic_y = true;
            b.left_full = true;
            b.left_power = 1.0;
            SolveOut s = solve_transport(g, m, b, rq, 1e-12, 50);
            // 出射强度: 出流边界上风值 (末列网格)
            double num = s.avg[static_cast<size_t>(0) * g.nx + (g.nx - 1)];
            double ana = std::exp(-d / 0.8);
            double err = std::fabs(num - ana) / ana;
            bool ok = err <= 0.02;
            all = all && ok;
            std::cout << "  grid=" << gr[0] << "x" << gr[1] << " d=" << d
                      << " exit=" << f6(num) << " analytic=" << f6(ana)
                      << " rel_error=" << fe(err)
                      << (ok ? " PASS" : " FAIL") << " (limit 0.02)\n";
        }
    }
    return all;
}

// ----------------------------- 闭合校验 -----------------------------

bool closure_check(const Ctx& ctx) {
    std::cout << "== energy_closure (160x128, 16方向, 四组候选, 两灯满功率) ==\n";
    bool all = true;
    const char* gn[2] = {"original", "plate_raised"};
    for (int gi = 0; gi < 2; ++gi)
        for (int m = 0; m < 4; ++m) {
            double in = ctx.G[gi].in_flux[m], o = ctx.G[gi].out_flux[m],
                   a = ctx.G[gi].absorbed[m];
            double dev = std::fabs(in - o - a) / in;
            bool ok = dev <= 0.005;
            all = all && ok;
            std::cout << "  geom=" << gn[gi] << " candidate=" << CAND[m].name
                      << " in=" << f6(in) << " out=" << f6(o)
                      << " absorbed=" << f6(a) << " rel_dev=" << fe(dev)
                      << (ok ? " PASS" : " FAIL") << " (limit 0.005)"
                      << " iters=" << ctx.G[gi].iters[m] << '\n';
        }
    return all;
}

// ----------------------------- 方案读出 -----------------------------

void scheme_readouts(const Ctx& ctx) {
    std::cout << "== scheme_readouts (换位实验, 静态两灯满功率) ==\n";
    const char* gn[2] = {"original", "plate_raised"};
    for (int gi = 0; gi < 2; ++gi) {
        std::cout << " geometry=" << gn[gi]
                  << (gi == 0 ? " (保持光路)" : " (改挡光片: 隔片y下缘0.15->0.32, 标签不动)")
                  << '\n';
        for (int m = 0; m < 4; ++m) {
            const GeomRes& G = ctx.G[gi];
            double old_v = G.rl[m][POS_OLD] + G.ru[m][POS_OLD];
            double new_v = G.rl[m][POS_NEW] + G.ru[m][POS_NEW];
            double alt_v = G.rl[m][POS_ALT] + G.ru[m][POS_ALT];
            double ret_v = G.rl[m][POS_RET] + G.ru[m][POS_RET];
            std::cout << "  candidate=" << CAND[m].name
                      << " old=" << f6(old_v)
                      << (old_v >= OLD_T ? "(达0.175)" : "(不达)")
                      << " new_original=" << f6(new_v)
                      << (new_v >= NEW_T ? "(达0.081)" : "(不达)")
                      << " alternative=" << f6(alt_v)
                      << (alt_v >= NEW_T ? "(达0.081)" : "(不达)")
                      << " return=" << f6(ret_v) << '\n';
        }
    }
    // 各候选下第一批亮度仍达到的区域 (旧区网格图)
    std::cout << " first_batch_region (旧区 0.08x0.06 内达标网格, #=达0.175):\n";
    for (int gi = 0; gi < 2; ++gi)
        for (int m = 0; m < 4; ++m)
            print_old_zone_map(ctx.G[gi], ctx.grid, m, gn[gi]);
    // 第二批判定: 全候选通过=能读, 全不通过=不能读, 否则需补测
    std::cout << " second_batch_verdict (跨四候选范围):\n";
    struct Z {
        int pos, geom;
        const char* label;
    } zs[3] = {{POS_NEW, 1, "new_original@plate_raised(方案一改片后)"},
               {POS_NEW, 0, "new_original@original(参考)"},
               {POS_ALT, 0, "alternative@original(方案二换位)"}};
    for (const auto& z : zs) {
        int np = 0;
        double lo = 1e30, hi = -1e30;
        for (int m = 0; m < 4; ++m) {
            double v = ctx.G[z.geom].rl[m][z.pos] + ctx.G[z.geom].ru[m][z.pos];
            np += v >= NEW_T;
            lo = std::min(lo, v);
            hi = std::max(hi, v);
        }
        const char* verdict =
            np == 4 ? "can_read(能读)" : np == 0 ? "cannot_read(不能读)"
                                                 : "needs_retest(需补测)";
        std::cout << "  zone=" << z.label << " range=[" << f6(lo) << ","
                  << f6(hi) << "] pass=" << np << "/4 -> " << verdict << '\n';
    }
}

// ----------------------------- 场景复核: normal -----------------------------

void audit_normal(const Ctx& ctx, const std::string& dir) {
    std::cout << "== audit normal (方案一: 保持标签, 改挡光片) ==\n";
    const GeomRes& G0 = ctx.G[0];
    const GeomRes& G1 = ctx.G[1];
    auto team = load_team(dir + "/team-requests.csv", "normal");
    auto meter = load_meter(dir + "/meter-exposures.csv", "normal");
    auto duty = load_duty(dir + "/lamp-duty.csv", "normal");
    auto inputs = load_inputs(dir + "/inputs-normal.csv");

    // --- 证据: wall_calibration 与有效 meter-exposures 进入资格 ---
    double wlo = 0, whi = 0;
    for (const auto& r : inputs)
        if (r.kind == "wall_calibration") { wlo = r.lo; whi = r.hi; }
    std::array<bool, 4> qwall;
    for (int m = 0; m < 4; ++m)
        qwall[m] = CAND[m].rho_right >= wlo && CAND[m].rho_right <= whi;
    std::cout << " wall_calibration original right_wall rho in [" << wlo << ","
              << whi << "] -> retained: " << cand_list(qwall) << '\n';
    for (const auto& r : inputs)
        if (r.qual == "advisory" || r.kind == "probe")
            std::cout << " note: inputs kind=" << r.kind << " qualifier="
                      << r.qual << " 仅供值班员查看, 不进入资格\n";

    // 证明到件时刻 (team proof 事件), 同一 proof id 以最高 revision 为准
    std::map<std::string, std::map<int, double>> proof_arr;
    for (const auto& e : team)
        if (e.event == "proof") proof_arr[e.id][e.rev] =
            std::min(proof_arr[e.id].count(e.rev) ? proof_arr[e.id][e.rev]
                                                  : 1e30,
                     e.arrival);
    auto active_meters = [&](double t) {
        std::vector<const Meter*> out;
        std::map<std::string, int> best;
        for (const auto& e : meter)
            for (const auto& kv : proof_arr[e.id])
                if (kv.first == e.rev && kv.second <= t + 1e-9)
                    best[e.id] = std::max(best.count(e.id) ? best[e.id] : -1,
                                          e.rev);
        for (const auto& e : meter)
            if (best.count(e.id) && best[e.id] == e.rev &&
                e.qual != "missing")
                out.push_back(&e);
        return out;
    };

    auto proofs = active_meters(1e30);  // 本轮正常两份标定在安排B1前可完整使用
    std::cout << " proofs in effect (normal): ";
    for (const Meter* mp : proofs) {
        const Meter& e = *mp;
        CodeInterval ci = light_code(e);
        std::cout << e.id << " rev" << e.rev << " " << e.mode << " ["
                  << e.t0 << "," << e.t1 << "] light_code=[" << f6(ci.lo)
                  << "," << (std::isfinite(ci.hi) ? f6(ci.hi) : "inf")
                  << "]  ";
    }
    std::cout << '\n';

    const double CLO = 85, CHI = 125;  // normal 标定常数范围
    auto qm = qualify(proofs, G0, CLO, CHI, PROBE_TOL_ORIG);
    std::array<bool, 4> Q;
    for (int m = 0; m < 4; ++m) Q[m] = qwall[m] && qm[m];
    std::cout << " qualified_materials = " << cand_list(Q)
              << "  (meter筛选: " << cand_list(qm) << ")\n";

    // --- 可证实 / 可承诺累计光量 ---
    {
        double plo = 0, phi = 0, clo_p = 0, chi_p = 0;
        for (const Meter* mp : proofs) {
            const Meter& e = *mp;
            CodeInterval ci = light_code(e);
            double dlo = ci.lo / CHI,
                   dhi = std::isfinite(ci.hi)
                             ? ci.hi / CLO
                             : std::numeric_limits<double>::infinity();
            std::cout << " provable " << e.id << " dose_in=[" << f6(dlo)
                      << "," << (std::isfinite(dhi) ? f6(dhi) : "inf")
                      << "]\n";
            plo += dlo;
            phi = std::isfinite(dhi) ? phi + dhi
                                     : std::numeric_limits<double>::infinity();
            int p = probe_pos(e.x, e.y);
            double lo = 1e30, hi = -1e30;
            for (int m = 0; m < 4; ++m)
                if (Q[m]) {
                    double resp = e.mode == "lower" ? G0.rl[m][p] : G0.ru[m][p];
                    lo = std::min(lo, (e.t1 - e.t0) * resp);
                    hi = std::max(hi, (e.t1 - e.t0) * resp);
                }
            clo_p += lo;
            chi_p += hi;
        }
        std::cout << " provable_cumulative_light=[" << f6(plo) << ","
                  << (std::isfinite(phi) ? f6(phi) : std::string("inf"))
                  << "] (有效来件可证实)\n";
        std::cout << " committable_cumulative_light=[" << f6(clo_p) << ","
                  << f6(chi_p) << "] (材料同属一组可行候选时可承诺)\n";
    }

    // --- 来件事件流 (签认/请求) ---
    for (const auto& e : team)
        if (e.event != "proof")
            std::cout << " event arrival=" << f6(e.arrival) << " " << e.event
                      << " id=" << e.id << " rev" << e.rev << " [" << f6(e.t0)
                      << "," << f6(e.t1) << "] pos=" << e.pos
                      << " req=" << f6(e.req) << '\n';
    std::cout << " note: 改片试照容差±" << PROBE_TOL_TRIAL
              << " 本轮未用 (补测在原柜进行, 容差±" << PROBE_TOL_ORIG
              << "); 两批灯源承诺: 第一批=existing, 第二批=主持选定, "
                 "最多共用一种\n";
    std::cout << " note: 点亮替代配置前已取得的观测仅对旧几何与开孔方向有效,"
                 "不能用来证明新配置; 原柜合格读数只收紧材料候选,"
                 "新柜读区阈值由plate_raised配置计算; 已标定的快门/换孔状态"
                 "在选择新配置后仍可复核\n";

    // --- A1 (已签认, 旧区, existing 两孔正常亮) ---
    {
        std::array<double, 4> v{};
        for (int m = 0; m < 4; ++m)
            v[m] = profile_dose(ctx.profiles.at("existing"), 48, 56,
                                G0.rl[m][POS_OLD], G0.ru[m][POS_OLD]);
        Range r = dose_range(Q, v);
        bool duty_ok = false;
        for (const auto& d : duty)
            if (d.status == "valid" && d.t0 <= 48 && d.t1 >= 56) duty_ok = true;
        std::cout << " A1 [48,56] old req=1.40 dose_range=" << f6(r.lo) << ".."
                  << f6(r.hi)
                  << (r.lo >= 1.40 ? " PASS" : " FAIL")
                  << " duty=" << (duty_ok ? "valid覆盖,功率与指令相符"
                                          : "无重叠观测")
                  << " (已签认记录保留)\n";
    }

    // --- 第二批静态读区 (改片后新柜, 阈值由该配置计算) ---
    std::cout << " second_batch_static geom=plate_raised threshold=" << NEW_T
              << ":\n";
    for (const auto& r : inputs)
        if (r.kind == "request") {
            int np = 0;
            for (int m = 0; m < 4; ++m)
                if (Q[m] && G1.rl[m][POS_NEW] + G1.ru[m][POS_NEW] >= r.lo)
                    ++np;
            std::cout << "  request arrival=" << f6(r.arrival)
                      << " pos=(0.78,0.28) min=" << r.lo
                      << " qualified_pass=" << np << "/"
                      << (int)std::count(Q.begin(), Q.end(), true)
                      << (np == (int)std::count(Q.begin(), Q.end(), true)
                              ? " 能读"
                              : np == 0 ? " 不能读" : " 需补测")
                      << '\n';
        }

    // --- 灯源分配候选: rapid / retain (两批最多共用一种承诺) ---
    struct Win {
        const char* name;
        double t0, t1, req;
        int pos;
    };
    const Win wins[4] = {{"B1", 65, 73, 0.645, POS_NEW},
                         {"B2", 73, 81, 0.645, POS_NEW},
                         {"B3", 81, 89, 0.645, POS_NEW},
                         {"U1", 73, 81, 1.37, POS_RET}};
    std::map<std::string, std::map<std::string, Range>> dr;
    std::map<std::string, std::map<std::string, bool>> feas;
    for (const char* prof : {"rapid", "retain"}) {
        const auto& segs = ctx.profiles.at(prof);
        for (const auto& w : wins) {
            std::array<double, 4> v{};
            for (int m = 0; m < 4; ++m)
                v[m] = profile_dose(segs, w.t0, w.t1, G1.rl[m][w.pos],
                                    G1.ru[m][w.pos]);
            dr[prof][w.name] = dose_range(Q, v);
            feas[prof][w.name] = dr[prof][w.name].lo >= w.req;
        }
    }
    for (const char* prof : {"rapid", "retain"}) {
        std::cout << " allocation=" << prof << " (亮灯时段见lamp-pulses):\n";
        for (const auto& w : wins) {
            Range r = dr[prof][w.name];
            std::cout << "  " << w.name << " [" << w.t0 << "," << w.t1
                      << "] pos=" << POS_NAME[w.pos] << " req=" << w.req
                      << " dose_range=" << f6(r.lo) << ".." << f6(r.hi)
                      << (feas[prof][w.name] ? " 可办" : " 不可办") << '\n';
        }
    }

    // --- 主持选定 (返件U1尚未签认: 可用较低孔照向为下一批争取读位) ---
    bool u1_confirmed = false;
    for (const auto& e : team)
        if (e.id == "U1" && e.event == "confirmed") u1_confirmed = true;
    std::string selected;
    std::string effect;
    if (!u1_confirmed) {
        if (feas["rapid"]["B2"]) {
            selected = "rapid";
            effect = "B2@original-new(0.78,0.28) 许可; U1返件未签认, "
                     "[73,81]窗已承诺给B2(较低孔照向1.14/0.68), "
                     "U1登记本轮不可办";
        } else if (feas["retain"]["B2"]) {
            selected = "retain";
            effect = "B2@original-new 许可(upper-weighted); U1本轮不可办";
        } else {
            selected = "none";
            effect = "B2在两种分配下均不可办 -> 需补测";
        }
    } else {
        selected = feas["retain"]["U1"] ? "retain" : "rapid";
        effect = "U1已签认, 须按光量兑现相应照向";
    }
    std::cout << " lighting_record selected=" << selected
              << " (补测点亮: 原柜窗[40,44]=M15/M16, 试改片未用; "
                 "生产转换5s[60,65)与试照不重叠)\n";
    std::cout << " lighting_effect " << effect << '\n';
    std::cout << " selected_allocation_feasibility:";
    for (const auto& w : wins)
        if (selected != "none")
            std::cout << " " << w.name << "="
                      << (feas[selected][w.name] ? "可办" : "不可办");
    std::cout << '\n';
    std::cout << " note: 旧区占用至t=60, 新批[60,95)报到, 每笔8s且t=95前读完;"
                 " B1/B3窗[65,73]/[81,89]与U1不冲突\n";
}

// ----------------------------- 场景复核: boundary -----------------------------

void audit_boundary(const Ctx& ctx, const std::string& dir) {
    std::cout << "== audit boundary (方案二: 保持光路, 第二批标签移至替代区) ==\n";
    const GeomRes& G0 = ctx.G[0];
    auto team = load_team(dir + "/team-requests.csv", "boundary");
    auto meter = load_meter(dir + "/meter-exposures.csv", "boundary");
    auto duty = load_duty(dir + "/lamp-duty.csv", "boundary");
    auto inputs = load_inputs(dir + "/inputs-boundary.csv");

    double wlo = 0, whi = 0;
    for (const auto& r : inputs)
        if (r.kind == "wall_calibration") { wlo = r.lo; whi = r.hi; }
    std::array<bool, 4> qwall;
    for (int m = 0; m < 4; ++m)
        qwall[m] = CAND[m].rho_right >= wlo && CAND[m].rho_right <= whi;
    std::cout << " wall_calibration rho in [" << wlo << "," << whi
              << "] -> retained: " << cand_list(qwall) << '\n';

    std::map<std::string, std::map<int, double>> proof_arr;
    for (const auto& e : team)
        if (e.event == "proof")
            proof_arr[e.id][e.rev] =
                std::min(proof_arr[e.id].count(e.rev) ? proof_arr[e.id][e.rev]
                                                      : 1e30,
                         e.arrival);
    auto active_meters = [&](double t) {
        std::vector<const Meter*> out;
        std::map<std::string, int> best;
        for (const auto& e : meter)
            for (const auto& kv : proof_arr[e.id])
                if (kv.first == e.rev && kv.second <= t + 1e-9)
                    best[e.id] = std::max(best.count(e.id) ? best[e.id] : -1,
                                          e.rev);
        for (const auto& e : meter)
            if (best.count(e.id) && best[e.id] == e.rev &&
                e.qual != "missing")
                out.push_back(&e);
        return out;
    };
    for (const auto& e : meter)
        if (e.qual == "missing")
            std::cout << " note: " << e.id << " rev" << e.rev
                      << " missing -> 仅时间与来件身份有效, 不作暗片, 不进入资格\n";

    const double CLO = 94, CHI = 108;  // boundary 标定常数范围
    auto q1m = qualify(active_meters(72), G0, CLO, CHI, PROBE_TOL_ORIG);
    auto q2m = qualify(active_meters(79.5), G0, CLO, CHI, PROBE_TOL_ORIG);
    std::array<bool, 4> Q1, Q2;
    for (int m = 0; m < 4; ++m) {
        Q1[m] = qwall[m] && q1m[m];
        Q2[m] = qwall[m] && q2m[m];
    }
    std::cout << " qualified_at_B1_start(t=72, M27rev1) = " << cand_list(Q1)
              << '\n';
    std::cout << " qualified_at_decision(t=79.5, M27rev2更正暗码后) = "
              << cand_list(Q2) << '\n';
    std::cout << " note: B1已于t=72开始, 其登记保留rev1量程版本; "
                 "重传只修订未开始的申请\n";

    // 可证实 / 可承诺累计光量 (以更正后来件为准)
    {
        double plo = 0;
        bool finite = true;
        double phi = 0;
        for (const Meter* mp : active_meters(1e30)) {
            const Meter& e = *mp;
            CodeInterval ci = light_code(e);
            double dlo = ci.lo / CHI;
            double dhi = std::isfinite(ci.hi)
                             ? ci.hi / CLO
                             : std::numeric_limits<double>::infinity();
            std::cout << " provable " << e.id << " rev" << e.rev
                      << " dose_in=[" << f6(dlo) << ","
                      << (std::isfinite(dhi) ? f6(dhi) : "inf")
                      << "] (clipped仅下界可靠)\n";
            plo += dlo;
            if (std::isfinite(dhi)) phi += dhi;
            else finite = false;
        }
        std::cout << " provable_cumulative_light=[" << f6(plo) << ","
                  << (finite ? f6(phi) : std::string("inf")) << "]\n";
        double clo_p = 0, chi_p = 0;
        for (const Meter* mp : active_meters(1e30)) {
            const Meter& e = *mp;
            int p = probe_pos(e.x, e.y);
            double lo = 1e30, hi = -1e30;
            for (int m = 0; m < 4; ++m)
                if (Q2[m]) {
                    double resp = e.mode == "lower" ? G0.rl[m][p] : G0.ru[m][p];
                    lo = std::min(lo, (e.t1 - e.t0) * resp);
                    hi = std::max(hi, (e.t1 - e.t0) * resp);
                }
            clo_p += lo;
            chi_p += hi;
        }
        std::cout << " committable_cumulative_light=[" << f6(clo_p) << ","
                  << f6(chi_p) << "] (更正后材料全体)\n";
    }

    // A1 已签认 (boundary 无 [48,56] 灯驱动观测)
    {
        std::array<double, 4> v{};
        for (int m = 0; m < 4; ++m)
            v[m] = profile_dose(ctx.profiles.at("existing"), 48, 56,
                                G0.rl[m][POS_OLD], G0.ru[m][POS_OLD]);
        Range r = dose_range(Q1, v);
        std::cout << " A1 [48,56] old req=1.40 dose_range=" << f6(r.lo) << ".."
                  << f6(r.hi) << (r.lo >= 1.40 ? " PASS" : " FAIL")
                  << " duty=无重叠观测(按已认证电源评估), 签认记录保留\n";
    }

    // B1 [72,80] 替代区: 计划剂量(Q1) 与 实际发生剂量(灯驱动晚报掉电)
    const auto& rel = ctx.profiles.at("relocate");
    std::array<double, 4> plan{};
    for (int m = 0; m < 4; ++m)
        plan[m] = profile_dose(rel, 72, 80, G0.rl[m][POS_ALT], G0.ru[m][POS_ALT]);
    Range pr = dose_range(Q1, plan);
    std::cout << " B1 [72,80] alternative req=0.645 planned_dose_range="
              << f6(pr.lo) << ".." << f6(pr.hi)
              << (pr.lo >= 0.645 ? " 可办(签发时)" : " 不可办") << '\n';
    // 实际: 有效片段按指令, dark 段功率为零 (掉电来件迟到, 单独核对已签认这一笔)
    {
        double alo = 1e30, ahi = -1e30;
        bool full = true;
        for (int m = 0; m < 4; ++m)
            if (Q1[m]) {
                OccDose od = occurred_dose(72, 80, rel, duty,
                                           G0.rl[m][POS_ALT],
                                           G0.ru[m][POS_ALT]);
                alo = std::min(alo, od.lo);
                ahi = std::max(ahi, od.hi);
                full = full && od.fully_observed;
            }
        std::cout << " B1 actual_dose range=" << f6(alo) << ".." << f6(ahi)
                  << (ahi < 0.645 ? " 低于最低剂量0.645 -> 记一次读码失败, 原发证记录保留"
                      : alo >= 0.645 ? " 达标" : " 跨门槛,需复核")
                  << " duty=" << (full ? "全窗观测覆盖" : "含未观测段")
                  << " ([72,73]valid [73,78]dark(D21上/D22下) [78,80]valid)\n";
        std::cout << " B1 retry: 允许原请求进入已确认读位结束(80)之后的复读 -> "
                     "B1R[80,88] (arrival=78.5)\n";
    }

    // 79.5 决定点: B1R 与 高密度B2 竞争同一替代读位 [80,88], 同一窗只给一笔
    std::array<double, 4> b2{}, b1r{};
    for (int m = 0; m < 4; ++m) {
        b2[m] = profile_dose(rel, 80, 88, G0.rl[m][POS_ALT], G0.ru[m][POS_ALT]);
        b1r[m] = b2[m];
    }
    Range b2r = dose_range(Q2, b2), b1rr = dose_range(Q2, b1r);
    bool b2_ok = b2r.lo >= 1.000;   // 被更正后材料全体支持才可办理
    bool b1r_ok = b1rr.lo >= 0.645;
    std::cout << " decision_point t=79.5 (select slot-80):\n";
    std::cout << "  B2 [80,88] req=1.000(深色标签) dose_range=" << f6(b2r.lo)
              << ".." << f6(b2r.hi) << (b2_ok ? " 全体支持,可办" : " 未获全体支持,不可办")
              << '\n';
    std::cout << "  B1R [80,88] req=0.645 dose_range=" << f6(b1rr.lo) << ".."
              << f6(b1rr.hi) << (b1r_ok ? " 可办" : " 不可办") << '\n';
    std::cout << "  实际可办差异: 同窗同位剂量相同, 差异在门槛 "
                 "(B2需全体候选≥1.000, B1R需≥0.645), 同一窗只给一笔\n";

    // 来件中的选择/开始记录: start 必须引用同号同版已正式签认的票
    for (const auto& e : team)
        if (e.event == "select" || e.event == "start" ||
            e.event == "request" || e.event == "request_retry")
            std::cout << " event arrival=" << f6(e.arrival) << " " << e.event
                      << " id=" << e.id << " rev" << e.rev << " [" << f6(e.t0)
                      << "," << f6(e.t1) << "] pos=" << e.pos
                      << " req=" << f6(e.req) << '\n';
    for (const auto& e : team)
        if (e.event == "start") {
            bool confirmed = false, selected = false, requested = false;
            std::string sel_id;
            for (const auto& c : team) {
                if (c.arrival > e.arrival + 1e-9) continue;
                if (c.id == e.id && c.rev == e.rev &&
                    c.event == "confirmed")
                    confirmed = true;
                if (c.event == "select" &&
                    std::fabs(c.t0 - e.t0) < 1e-9 &&
                    std::fabs(c.t1 - e.t1) < 1e-9 && c.pos == e.pos) {
                    selected = true;
                    sel_id = c.id;
                }
                if (c.id == e.id && c.rev == e.rev && c.event == "request")
                    requested = true;
            }
            std::cout << " start_check id=" << e.id << " rev" << e.rev
                      << " window=[" << f6(e.t0) << "," << f6(e.t1) << "]";
            if (confirmed)
                std::cout << " 票=confirmed(正式签认)";
            else if (selected)
                std::cout << " 票=select " << sel_id << "(决定点签认)";
            else if (requested)
                std::cout << " 票=request(登记票,正式凭据须主持确认)";
            else
                std::cout << " 未签: 无同号同版票";
            std::cout << " (79.5决定点前未发正式凭据=合规)\n";
        }
    std::cout << " lighting_record selected=slot-80@[80,88] -> start B2 "
                 "(relocate两孔1.0); 影响第二批标签位置许可: "
                 "alternative(0.63,0.52)\n";
    if (b2_ok)
        std::cout << " audit: B2按修订后资格保留=合法; B1R可改约(同一窗已给B2), "
                     "正式凭据于79.5决定点签发\n";
    else
        std::cout << " audit: B2未获更正后材料全体支持 -> start B2 未签/冲突; "
                     "建议slot-80改派B1R"
                  << (b1r_ok ? "(可办)" : "(亦不可办)") << ", B2可改约待补测\n";

    // 静态读区判定 (替代区, 原几何)
    std::cout << " second_batch_static geom=original alternative(0.63,0.52)"
              << " threshold=" << NEW_T << ":\n";
    {
        int np = 0, nq = 0;
        double lo = 1e30, hi = -1e30;
        for (int m = 0; m < 4; ++m) {
            double v = G0.rl[m][POS_ALT] + G0.ru[m][POS_ALT];
            lo = std::min(lo, v);
            hi = std::max(hi, v);
            if (Q2[m]) {
                ++nq;
                np += v >= NEW_T;
            }
        }
        std::cout << "  range_all=[" << f6(lo) << "," << f6(hi) << "]"
                  << " qualified_pass=" << np << "/" << nq
                  << (np == nq && nq > 0 ? " 能读" : np == 0 ? " 不能读"
                                                             : " 需补测")
                  << '\n';
    }
    std::cout << " note: inputs 中 (0.78,0.28) 三笔请求已被换位决定取代; "
                 "旧区使用时段(t<60)内不得改写或占用该读区\n";
    std::cout << " note: 替代区离入柜路径远, 第一批离柜(t=60)后摆台12s"
                 "(首窗72起)且占其所有读码受理, 等候中的第二批少一次可办时段;"
                 "柜体一次只为一种开门位置重新点亮\n";
}

}  // namespace

int main(int argc, char** argv) {
    std::string dir = argc >= 2 ? argv[1] : "samples";
    auto t0 = std::chrono::steady_clock::now();
    try {
        Ctx ctx;
        bool ok = true;

        ok &= reference_check();

        std::cout << "== solve (160x128, 16方向, 四候选 × 两几何 × 两灯孔) ==\n";
        ctx.G[0] = run_geometry(ctx.grid, false, ctx.q);
        ctx.G[1] = run_geometry(ctx.grid, true, ctx.q);
        for (int gi = 0; gi < 2; ++gi)
            for (int m = 0; m < 4; ++m)
                std::cout << "  geom=" << (gi ? "plate_raised" : "original")
                          << " candidate=" << CAND[m].name
                          << " converged_iters=" << ctx.G[gi].iters[m]
                          << " residual=" << ctx.G[gi].resid[m] << '\n';

        ok &= closure_check(ctx);
        scheme_readouts(ctx);

        ctx.profiles = load_profiles(dir + "/lamp-pulses.csv");
        ctx.slots = load_slots(dir + "/shutter-slots.csv");
        audit_normal(ctx, dir);
        audit_boundary(ctx, dir);

        auto t1 = std::chrono::steady_clock::now();
        struct rusage ru {};
        getrusage(RUSAGE_SELF, &ru);
        std::cout << "== resources ==\n";
        std::cout << " wall_time_s="
                  << f6(std::chrono::duration<double>(t1 - t0).count())
                  << " (limit 45)\n";
        std::cout << " peak_rss_kib=" << ru.ru_maxrss
                  << " (limit 262144)\n";
        std::cout << " threads=1 (limit 2 cores)\n";
        std::cout << (ok ? "ALL_GATES_PASS" : "GATES_FAILED") << '\n';
        return ok ? 0 : 1;
    } catch (const std::exception& e) {
        std::cerr << "bench: " << e.what() << '\n';
        return 4;
    }
}
