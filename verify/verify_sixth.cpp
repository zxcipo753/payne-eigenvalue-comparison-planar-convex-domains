#include "compact_fan.hpp"
#include "dyadic_count.hpp"
#include "second_query.hpp"
#include <iostream>

namespace proof {
struct Sixth {
    Cover cover;
    CompactFan fan;
    Query policy;
    Box left,right;
    int axis,end,cut,cells;
    int leaves=0,nodes=0,depth=0,discard=0,probes=0,slabs=0;
    std::map<Polygon,int> estimates;
    Sixth(int bins,int start,int finish,int level,int steps):cover(bins,3),fan(min(start,3000),80),
        left(Box(start)/1000),right(Box(finish)/1000),axis(start),end(finish),cut(level),cells(steps) {
        assert((bins==24 || bins==32 || bins==40) && axis>=2000 && axis<end && end<=40000 && steps>=48 && steps<=400);
        assert(0<level && level<200000);
    }
    Polygon inner(const Polygon &included) const {
        Polygon points=fan.base;
        points.insert(points.end(),included.begin(),included.end());
        return hull(points);
    }
    bool pass(const Outline &shape,int count,int level,bool quick) const {
        Profile profile(shape,count,true);
        Box threshold=Box(level)/10000;
        if(quick)return dyadic_count(profile.cells,profile.extent,left,right,threshold,6)<6;
        return half_count(profile.cells,profile.extent,left,right,threshold,false,6,1)<6;
    }
    void go(const Bins &bins,Polygon &inside,Polygon &outside,int level) {
        int step=inside.size()+outside.size();
        ++nodes;
        depth=max(depth,step);
        auto shape=cover.outer(bins,inside,outside);
        if(shape.empty()){++discard;return;}
        Int top=0,bottom=0;
        for(auto point:shape) {
            top=max(top,ceil_ratio(Wide(point.vert)*grid,point.den));
            bottom=max(bottom,ceil_ratio(-Wide(point.vert)*grid,point.den));
        }
        Int height=(top+bottom+1)/2;
        if(Wide(level)*height*height<=Wide(92700)*grid*grid) {++leaves;++slabs;return;}
        int count=min(1024,cells*(step<5?1:step<11?2:step<17?3:4));
        bool quick=axis<2580;
        if(pass(shape,count,level,quick)){++leaves;return;}
        Point trial=policy.choose(shape,inner(inside),inside);
        if(quick && (step>=31 || trial.square()<=grid*grid) && pass(shape,384,level,false)){++leaves;return;}
        if(step>=45 || nodes>2000000 || trial.square()<=grid*grid) {
            std::cerr<<"unresolved "<<axis<<" "<<end<<" step "<<step<<" nodes "<<nodes<<" t "<<level<<" bins";
            for(auto pos:bins)std::cerr<<" "<<pos;
            std::cerr<<std::endl;
            std::exit(2);
        }
        assert(trial.square()<=4*grid*grid);
        inside.push_back(trial);
        auto polygon=inner(inside);
        int target=level;
        auto iter=estimates.find(polygon);
        if(iter==estimates.end()) {
            if(fan.cache.size()>400000)fan.cache.clear();
            if(estimates.size()>200000)estimates.clear();
            int result=axis<=3000?fan.upper(polygon,level,6):fan.fan.upper(polygon,axis,level,6);
            if(result<level)estimates.emplace(polygon,result);
            target=min(level,result);
            ++probes;
        } else target=min(level,iter->second);
        go(bins,inside,outside,target);
        inside.pop_back();outside.push_back(trial);
        go(bins,inside,outside,level);
        outside.pop_back();
    }
    void run() {
        auto cases=cover.cases();
        assert(cases.size()==(cover.size==40?2883u:cover.size==32?745u:152u));
        for(const auto &bins:cases) {
            Polygon inside,outside;
            go(bins,inside,outside,cut);
        }
        assert(nodes==2*(leaves+discard)-int(cases.size()) && leaves>0);
        std::cout<<"PASS "<<axis<<" "<<end<<" cutoff "<<cut<<" roots "<<cases.size()<<" nodes "<<nodes
                 <<" leaves "<<leaves<<" discarded "<<discard<<" depth "<<depth<<" probes "<<probes<<" slabs "<<slabs<<std::endl;
    }
};
}

int main() {
    proof::check_environment();
    int left,right,level,grid,cells,total=0;
    while(std::cin>>left>>right>>level>>grid>>cells) {
        proof::Sixth(grid,left,right,level,cells).run();
        ++total;
    }
    assert(total>0);
    std::cout<<"BLOCKS "<<total<<std::endl;
}
