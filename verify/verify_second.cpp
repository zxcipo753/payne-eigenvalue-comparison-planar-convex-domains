#include "compact_fan.hpp"
#include "dyadic_count.hpp"
#include "second_query.hpp"
#include <iostream>

namespace proof {
struct Second {
    Cover cover;
    CompactFan fan;
    Query policy;
    Box left,right;
    int cut,cells;
    int leaves=0,nodes=0,depth=0,discard=0,probes=0,fallback=0;
    std::map<Polygon,int> estimates;
    Second(int bins,int axis,int end,int level,int steps):cover(bins,3),fan(axis,80),left(Box(axis)/1000),right(Box(end)/1000),cut(level),cells(steps) {
        assert(bins==40 && axis>=1500 && axis<end && end<=2100 && steps>=48 && steps<=96);
        assert(0<level && level<=140000);
    }
    Polygon inner(const Polygon &included) const {
        Polygon points=fan.base;
        points.insert(points.end(),included.begin(),included.end());
        return hull(points);
    }
    void go(const Bins &bins,Polygon &inside,Polygon &outside,int level) {
        int step=inside.size()+outside.size();
        ++nodes;
        assert(step<55 && nodes<20000000);
        depth=max(depth,step);
        auto shape=cover.outer(bins,inside,outside);
        if(shape.empty()){++discard;return;}
        int count=cells*(step<5?1:step<11?2:step<17?3:4);
        Profile profile(shape,count,true);
        Box threshold=Box(level)/10000;
        if(dyadic_count(profile.cells,profile.extent,left,right,threshold,2)<2){++leaves;return;}
        Point trial=policy.choose(shape,inner(inside),inside);
        if(step>=25 || trial.square()<=grid*grid) {
            Profile fine(shape,320,true);
            if(half_count(fine.cells,fine.extent,left,right,threshold,false,2,1)<2){++leaves;++fallback;return;}
        }
        assert(trial.square()>grid*grid && trial.square()<=4*grid*grid);
        inside.push_back(trial);
        auto polygon=inner(inside);
        int target=level;
        auto iter=estimates.find(polygon);
        if(iter==estimates.end()) {
            if(fan.cache.size()>400000)fan.cache.clear();
            if(estimates.size()>200000)estimates.clear();
            int result=fan.upper(polygon,level,2);
            if(result<level)estimates.emplace(polygon,result);
            target=min(level,result);
            ++probes;
        } else target=min(level,iter->second);
        go(bins,inside,outside,target);
        inside.pop_back();outside.push_back(trial);
        go(bins,inside,outside,level);
        outside.pop_back();
    }
    void run(int axis,int end) {
        auto cases=cover.cases();
        assert(cases.size()==2883);
        for(const auto &bins:cases) {
            Polygon inside,outside;
            go(bins,inside,outside,cut);
        }
        assert(nodes==2*(leaves+discard)-int(cases.size()) && leaves>0);
        std::cout<<"PASS "<<axis<<" "<<end<<" cutoff "<<cut<<" roots "<<cases.size()<<" nodes "<<nodes
                 <<" leaves "<<leaves<<" discarded "<<discard<<" depth "<<depth<<" probes "<<probes<<" fallback "<<fallback<<std::endl;
    }
};
}

int main() {
    proof::check_environment();
    int left,right,level,grid,cells,total=0;
    while(std::cin>>left>>right>>level>>grid>>cells) {
        proof::Second(grid,left,right,level,cells).run(left,right);
        ++total;
    }
    assert(total>0);
    std::cout<<"BLOCKS "<<total<<std::endl;
}
