#include "contact_fan.hpp"
#include <iostream>

namespace proof {
using Span=std::pair<int,int>;
using Spans=vector<Span>;

struct Tangents {
    static constexpr int size=32,period=size*Cover::fine;
    Cover cover{size,3};
    Fan fan;
    Cuts walls;
    Polygon base=circle(56);
    std::map<Polygon,int> estimates;
    int left,right,cutoff,cells;
    int roots=0,nodes=0,leaves=0,discards=0,depth=0;
    Tangents(int start,int stop,int level,int count):left(start),right(stop),cutoff(level),cells(count) {
        assert(1000<=left && left<right && right<=30000 && level>0 && level<400000);
        for(int pos=0;pos<16;++pos) {
            Line line={cover.normal(pos*period/16),2*grid};
            walls.push_back(line);walls.push_back(line);
        }
        for(int sign:{-1,1})for(Point point:{Point{sign,0},Point{0,sign}}) {
            walls.push_back({point,2});walls.push_back({point,2});
        }
    }
    void go(Spans &arcs,int step,int inherited) {
        ++nodes;depth=max(depth,step);
        Polygon inside;
        Cuts cuts=walls;
        int prev=arcs.back().second-period;
        for(auto [first,last]:arcs) {
            if(first>prev) {
                Point pole=cover.pole(prev,min(first,prev+3*period/8));
                if(pole.square()>4*grid*grid) {++discards;return;}
                assert(first-prev<3*period/8);
                for(auto other:inside)if(pole.dot(other)<-2*grid*grid) {++discards;return;}
                inside.push_back(pole);
                Line line={-pole,2*grid};
                cuts.push_back(line);cuts.push_back(line);
            }
            prev=last;
            for(int edge:{first,last})cuts.push_back({cover.normal(edge),grid});
        }
        auto shape=cover.outline(std::move(cuts));
        auto pass=[&](int target,int count) {
            Profile profile(shape,count,true);
            return half_count(profile.cells,profile.extent,Box(left)/1000,Box(right)/1000,Box(target)/10000,false,2,1)<2;
        };
        int count=step<6?cells:step<10?2*cells:4*cells;
        if(pass(inherited,count)) {++leaves;return;}
        int target=inherited;
        if(!inside.empty()) {
            inside.insert(inside.end(),base.begin(),base.end());
            auto polygon=hull(inside);
            auto iter=estimates.find(polygon);
            if(iter==estimates.end())iter=estimates.emplace(polygon,fan.upper(polygon,left,cutoff,2)).first;
            target=min(inherited,iter->second);
            if(target<inherited && pass(target,count)) {++leaves;return;}
        }
        int choice=-1,length=arcs.size();
        double score=0;
        for(int pos=0;pos<length;++pos) {
            auto [first,last]=arcs[pos];
            if(last-first<2)continue;
            int before=pos?arcs[pos-1].second:arcs.back().second-period;
            int after=pos+1<length?arcs[pos+1].first:arcs.front().first+period;
            double value=(last-first)*(after-before)*(.45+std::abs(cover.normal((first+last)/2).vertical)/double(grid));
            if(value>score) {score=value;choice=pos;}
        }
        if(choice<0 || nodes>400000 || step>30) {
            std::cerr<<"unresolved "<<left<<" "<<right<<" t "<<target<<" nodes "<<nodes<<" depth "<<step<<std::endl;
            std::exit(2);
        }
        auto original=arcs[choice];
        int mid=(original.first+original.second)/2;
        arcs[choice].second=mid;go(arcs,step+1,target);
        arcs[choice]={mid,original.second};go(arcs,step+1,target);
        arcs.insert(arcs.begin()+choice,{original.first,mid});go(arcs,step+1,target);
        arcs.erase(arcs.begin()+choice);arcs[choice]=original;
    }
    void run() {
        for(int mask=1;mask<256;++mask) {
            bool canonical=true;
            for(int sign:{-1,1})for(int shift:{0,4}) {
                int other=0;
                for(int pos=0;pos<8;++pos)if((mask>>pos)&1)other|=1<<((sign*pos-(sign<0)+shift+8)%8);
                if(other<mask)canonical=false;
            }
            if(!canonical)continue;
            Spans arcs;
            for(int pos=0;pos<8;++pos)if((mask>>pos)&1)arcs.push_back({pos*period/8,(pos+1)*period/8});
            ++roots;go(arcs,0,cutoff);
        }
        assert(2*nodes==3*(leaves+discards)-roots && leaves>0);
        std::cout<<"PASS "<<left<<" "<<right<<" roots "<<roots<<" leaves "<<leaves<<" discards "<<discards<<" depth "<<depth<<std::endl;
    }
};
}

int main() {
    proof::check_environment();
    int left,right,level,cells,total=0;
    while(std::cin>>left>>right>>level>>cells) {
        proof::Tangents test(left,right,level,cells);
        test.run();++total;
    }
    assert(total>0);
    std::cout<<"BLOCKS "<<total<<std::endl;
}
