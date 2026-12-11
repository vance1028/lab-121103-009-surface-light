#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

static std::vector<std::string> fields(const std::string& line) {
    std::istringstream row(line);
    std::vector<std::string> result;
    std::string field;
    while (std::getline(row, field, ',')) result.push_back(field);
    return result;
}

int main(int argc,char**argv) {
    if(argc!=2)return 2;
    std::ifstream input(argv[1]);std::string line;
    if(!std::getline(input,line)||line!="kind,configuration,x,y,duration,arrival,lower,upper,qualifier")return 3;
    const auto header=fields(line);
    const auto lower=std::find(header.begin(),header.end(),"lower")-header.begin();
    const auto upper=std::find(header.begin(),header.end(),"upper")-header.begin();
    const auto qualifier=std::find(header.begin(),header.end(),"qualifier")-header.begin();
    int n=0;
    while(std::getline(input,line)) {
        auto row=fields(line);
        if(row.size()!=header.size() || std::any_of(row.begin(),row.end(),[](const auto& value){return value.empty();})) return 4;
        try {
            std::size_t left=0,right=0;
            double lo=std::stod(row[lower],&left),hi=std::stod(row[upper],&right);
            if(left!=row[lower].size() || right!=row[upper].size() || !std::isfinite(lo)||!std::isfinite(hi)||lo>hi)return 4;
        } catch(const std::exception&) { return 4; }
        std::cout<<"kind="<<row[0];
        for(std::size_t col=1;col<header.size();++col) std::cout<<' '<<header[col]<<'='<<row[col];
        if(row[qualifier]=="clipped") std::cout<<" calibrated_bound=lower_only";
        std::cout<<'\n';++n;
    }
    return n>1?0:5;
}
