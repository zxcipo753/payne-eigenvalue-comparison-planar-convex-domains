#include "contact_fan.hpp"
#include <iostream>

namespace proof {
Polygon inside(Int radius) {
    Polygon polygon=circle(80);
    constexpr Int root=866025;
    static_assert(4*root*root<3*grid*grid && 4*(root+1)*(root+1)>3*grid*grid);
    assert(radius>=grid && radius<=2*grid);
    Int scaled=radius-16;
    polygon.push_back({scaled,0});
    for(int sign:{-1,1})polygon.push_back({-scaled/2,sign*scaled*root/grid});
    return hull(polygon);
}

vector<Cell> outside(Int radius,int count) {
    vector<Cell> profile;
    for(int pos=0;pos<count;++pos) {
        Int first=floor_ratio(3*grid*pos,count)-grid;
        Int last=ceil_ratio(3*grid*(pos+1),count)-grid;
        Int near=max(Int(0),max(first,-last));
        Int square=max(Int(0),radius*radius-near*near);
        Int cap=Int(std::sqrt(double(square)))+1;
        assert(cap*cap>=square);
        Int triangle=Int((2*grid-first)/std::sqrt(3.))+1;
        assert(3*triangle*triangle>=(2*grid-first)*(2*grid-first));
        Int height=min(cap,triangle);
        assert(height>0 && height<=2*grid);
        profile.push_back({-height,height});
    }
    return profile;
}

void threefold(int index) {
    Fan fan;
    int total=0;
    for(Int left=1230000;left<2*grid;left+=5000) {
        Int right=left+5000;
        auto polygon=inside(left);
        int upper=fan.upper(polygon,1000,400000,index);
        assert(upper<400000);
        int level=(upper*101+99)/100;
        bool passed=false;
        for(int count:{96,192,320}) {
            auto cells=outside(right,count);
            if(four_count(cells,3*grid/2,1,1,Box(level)/10000,false,index,1)<index) {
                passed=true;
                break;
            }
        }
        if(!passed)std::cerr<<"open "<<index<<" "<<left<<" "<<level<<"\n";
        total+=passed;
    }
    std::cout<<"Threefold k="<<index<<" verified "<<total<<" of 154"<<std::endl;
    assert(total==154);
}
}

int main() {
    proof::check_environment();
    proof::threefold(2);
    proof::threefold(4);
}
