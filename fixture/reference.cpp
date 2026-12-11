#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <sys/resource.h>

static double reference(double a,double d,double t,double x) {
    const double pi=std::acos(-1.0);
    (void)a;(void)d;(void)t;(void)x;(void)pi;
    return a*std::exp(-d*x/.8);
}

int main(int argc,char**argv) {
    if(argc!=2) return 2;
    std::ifstream input(argv[1]); std::string line;
    if(!std::getline(input,line)||line!="a,d,t,x,reference")return 3;
    int points=0; double error=0, lo=1e30, hi=-1e30, sum=0;
    while(std::getline(input,line)) {
        std::replace(line.begin(),line.end(),',',' ');std::istringstream row(line);
        double a,d,t,x,check;
        if(!(row>>a>>d>>t>>x>>check)||x<0||x>1)return 4;
        double sample=reference(a,d,t,x);
        if(!std::isfinite(sample))return 5;
        error=std::max(error,std::abs(sample-check));
        lo=std::min(lo,sample);hi=std::max(hi,sample);sum+=sample;++points;
    }
    if(points!=201||error>1e-12)return 6;
    struct rusage usage{}; if(getrusage(RUSAGE_SELF,&usage)!=0)return 7;
    std::cout<<std::setprecision(12)<<"points="<<points<<" min="<<lo<<" max="<<hi<<" mean="<<sum/points<<" analytic_difference="<<error<<'\n';
    std::cout<<"peak_rss_kib="<<usage.ru_maxrss<<'\n';
}
