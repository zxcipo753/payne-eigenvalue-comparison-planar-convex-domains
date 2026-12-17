#include "contact_fan.hpp"
#include "dyadic_count.hpp"
#include "local_moments.hpp"
#include <iostream>
#include <string>

void tables() {
    using namespace proof;
    SliceTable three,even(1),odd(2);
    Transverse<6> six;
    std::cout<<std::hexfloat;
    auto report=[](Box value){std::cout<<value.low<<' '<<value.high<<'\n';};
    for(int size:{3,4,6})for(int kind:{0,1}) {
        int limit=size==3?48:size==4?64:96;
        for(int slot=0;slot<=16*limit;++slot) {
            for(int row=0;row<size;++row)for(int col=row;col<size;col+=2) {
                if(size==6)report(six.values[kind][slot][row][col]);
                else {
                    const auto &entry=(size==3?three:(row%2?odd:even)).values[kind][slot];
                    if(row!=col)report(entry.cross);
                    else if(size==3 && row==1)report(entry.linear);
                    else report(row<2?entry.base:entry.second);
                }
            }
        }
    }
}

int main(int argc,char **argv) {
    using namespace proof;
    check_environment();
    if(argc==2 && std::string(argv[1])=="--tables") {tables();return 0;}
    assert(argc==1);
    Fan fan;
    int mode,count,left,right,level;
    while(std::cin>>mode>>count>>left>>right>>level) {
        assert(0<left && left<=right);
        Box start=Box(left)/1000,stop=Box(right)/1000,target=Box(level)/10000;
        if(mode==0) {
            Polygon points(count);
            for(auto &point:points)std::cin>>point.horizontal>>point.vertical;
            std::cout<<fan.count(fan.sectors(points,start),target)<<"\n";
        } else {
            vector<Cell> cells(count);
            for(auto &cell:cells)std::cin>>cell.lower>>cell.upper;
            if(mode==6)std::cout<<local_count<6>(cells,grid,start,stop,target,500)<<"\n";
            else if(mode==-3)std::cout<<dyadic_count(cells,grid,start,stop,target,500)<<"\n";
            else {
                assert(mode==3 || mode==4);
                auto measure=mode==3?half_count:four_count;
                std::cout<<measure(cells,grid,start,stop,target,false,500,1)<<"\n";
            }
        }
        assert(std::cin);
    }
}
