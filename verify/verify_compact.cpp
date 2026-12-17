#include "compact_fan.hpp"
#include "dyadic_count.hpp"
#include <iostream>
#include <string>

using namespace proof;

void report() {
    static const Reduced reduced;
    auto scaled=[](double value) {
        Int result=std::llround(value*0x1p24);
        assert(result*0x1p-24==value);
        return result;
    };
    for(int row=0;row<Reduced::rows;++row)for(int col=0;col<Reduced::cols;++col) {
        std::cout<<scaled(reduced.limits[row]);
        auto pair=reduced.table[row][col];
        for(auto entry:{pair.slope,pair.value}) {
            for(double value:{entry.base,entry.linear,entry.second,entry.cross})std::cout<<' '<<scaled(value);
        }
        std::cout<<'\n';
    }
}

int main(int argc,char **argv) {
    check_environment();
    if(argc==2 && std::string(argv[1])=="--table") {report();return 0;}
    assert(argc==1);
    CompactFan fan(1750,16);
    int mode,count,level;
    while(std::cin>>mode>>count>>level) {
        if(mode==0 || mode==1) {
            Polygon points(count);
            for(auto &point:points)std::cin>>point.horizontal>>point.vertical;
            if(mode==1)points.insert(points.end(),fan.base.begin(),fan.base.end());
            auto polygon=hull(points);
            std::cout<<fan.count(fan.pieces(polygon),level*10000)<<' '<<polygon.size();
            for(auto point:polygon)std::cout<<' '<<point.horizontal<<' '<<point.vertical;
            std::cout<<'\n';
        } else {
            assert(mode==2);
            vector<Cell> cells(count);
            for(auto &cell:cells)std::cin>>cell.lower>>cell.upper;
            std::cout<<dyadic_count(cells,grid,Box(1.75-0x1p-32),Box(1.75),level,500)<<'\n';
        }
        assert(std::cin);
    }
}
