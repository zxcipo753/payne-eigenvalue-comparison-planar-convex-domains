#include "contact_fan.hpp"
#include "local_moments.hpp"
#include <iostream>

namespace proof {
struct Search {
    Cover cover;
    Fan fan;
    Polygon base=circle(56);
    Polygon rays=circle(256);
    int left,right,cellcount,index,factor;
    int leaves=0,discard=0,nodes=0,depth=0,refined=0,slabs=0;
    bool local=false,adaptive=false;
    std::map<Polygon,int> estimates;
    Search(int size,int start,int stop,int cells,int target,int ratio,int mode):cover(size,mode),left(start),right(stop),cellcount(cells),index(target),factor(ratio) {
        assert(1000<=left && left<right && right<=30000 && cellcount>=16 && cellcount<=256);
        assert(index>=2 && index<=10 && factor>=90 && factor<=120);
    }
    Polygon inner(const Polygon &inside) const {
        auto result=base;
        for(auto point:inside) {result.push_back(point);result.push_back(cover.reflect(point));}
        return hull(result);
    }
    Point choose(const Outline &shape,const Polygon &inside,const Polygon &included,const Polygon &excluded) const {
        double score=0;
        Point best={};
        for(auto vertex:shape) {
            if(cover.mode!=3 && (cover.mode==2?vertex.hor>0:vertex.vert<0))continue;
            double hor=double(vertex.hor)/vertex.den,vert=double(vertex.vert)/vertex.den;
            double radius=sqrt(hor*hor+vert*vert);
            if(radius<1.003)continue;
            double arg=atan2(vert,hor);
            double low=1;
            auto prev=inside.back();
            for(auto point:inside) {
                if(prev.horizontal*vert>=prev.vertical*hor && hor*point.vertical>=vert*point.horizontal) {
                    double det=hor*(point.vertical-prev.vertical)-vert*(point.horizontal-prev.horizontal);
                    low=max(low,radius*prev.cross(point)/(grid*det));
                }
                prev=point;
            }
            double weight=.7+std::abs(hor*vert)/radius/radius;
            double value=(radius-low)*weight;
            if(value<=score)continue;
            int index=(int(std::round(128*arg/3.141592653589793))+256)%256;
            auto ray=rays[index];
            double fraction=cover.mode==3?.21:.286;
            Int ratio=min(Int(255),std::llround(128*(low+fraction*(radius-low))));
            if(ratio<=128 || ratio>=256)continue;
            Point candidate={ray.horizontal*ratio/128,ray.vertical*ratio/128};
            auto used=[&](const Polygon &list){
                for(auto point:list)if(candidate==point || candidate==cover.reflect(point))return true;
                return false;
            };
            if(used(included) || used(excluded))continue;
            score=value;best=candidate;
        }
        assert(best.square()>grid*grid && best.square()<=4*grid*grid);
        return best;
    }
    bool test(const Outline &shape,int count,int mode,Box start,Box stop,Box level) const {
        Profile profile(shape,count,mode==1);
        if(local) {
            assert(mode==1 && cover.mode==3 && index==4);
            return local_count<6>(profile.cells,profile.extent,start,stop,level,index)<index;
        }
        int remaining=index;
        for(bool odd:{true,false}) {
            auto check=index>=4 && left<2500?four_count:half_count;
            remaining-=check(profile.cells,profile.extent,start,stop,level,odd,remaining,mode);
            if(remaining<=0)return false;
            if(mode==1)break;
        }
        return remaining>0;
    }
    bool accept(const Outline &shape,int level,int count) const {
        Box start=Box(left)/1000,stop=Box(right)/1000,threshold=Box(level)/10000;
        if(test(shape,count,cover.mode==3?1:cover.mode,start,stop,threshold))return true;
        if(cover.mode!=1 || left>1450 || index!=4)return false;
        Outline rotated;
        for(auto point:shape)rotated.push_back({-point.vert,point.hor,point.den});
        return test(rotated,count,2,1/stop,1/start,threshold*stop*stop);
    }
    void go(const Bins &bins,Polygon &included,Polygon &excluded,int level) {
        ++nodes;
        int step=included.size()+excluded.size();
        depth=max(depth,step);
        auto shape=cover.outer(bins,included,excluded);
        if(shape.empty()) {++discard;return;}
        Int top=0,bottom=0;
        for(auto point:shape) {
            top=max(top,ceil_ratio(Wide(point.vert)*grid,point.den));
            bottom=max(bottom,ceil_ratio(-Wide(point.vert)*grid,point.den));
        }
        Int height=(top+bottom+1)/2;
        if(Wide(level)*height*height<=Wide(92700)*grid*grid) {++leaves;++slabs;return;}
        if(adaptive) {
            int count=cellcount*(step<5?1:step<11?2:step<17?3:4);
            if(accept(shape,level,count)) {++leaves;refined+=step>=5;return;}
        } else {
            if(accept(shape,level,cellcount)) {++leaves;return;}
            if(step>6 && accept(shape,level,cellcount*2)) {++refined;++leaves;return;}
            if(step>13 && accept(shape,level,cellcount*4)) {++refined;++leaves;return;}
        }
        if(step>=60 || nodes>(adaptive?900000:300000)) {
            std::cerr<<"subdivision limit at "<<left<<" "<<right<<" t "<<level<<" depth "<<step<<" nodes "<<nodes<<" bins";
            for(auto pos:bins)std::cerr<<" "<<pos;
            std::cerr<<"\n";
            std::exit(2);
        }
        Point query=choose(shape,inner(included),included,excluded);
        included.push_back(query);
        auto polygon=inner(included);
        auto iter=estimates.find(polygon);
        if(iter==estimates.end()) {
            int target=fan.upper(polygon,left,400000,index);
            int improved=(target*factor+99)/100;
            iter=estimates.emplace(polygon,improved).first;
        }
        go(bins,included,excluded,min(level,iter->second));
        included.pop_back();
        excluded.push_back(query);
        go(bins,included,excluded,level);
        excluded.pop_back();
    }
    void run(int level) {
        assert(level>0 && level<=4000*factor);
        auto cases=cover.cases();
        for(const auto &bins:cases) {
            Polygon included,excluded;
            go(bins,included,excluded,level);
        }
        assert(nodes==2*(leaves+discard)-int(cases.size()) && leaves>0);
        std::cout<<"PASS "<<left<<" "<<right<<" grid "<<cover.size<<" roots "<<cases.size()<<" leaves "<<leaves
                 <<" slabs "<<slabs<<" discarded "<<discard<<" refined "<<refined<<" depth "<<depth
                 <<" fan "<<estimates.size()<<std::endl;
    }
};
}

int main() {
    proof::check_environment();
    int left,right,level,grid,cells,index,factor,mode,total=0;
    while(std::cin>>left>>right>>level>>grid>>cells>>index>>factor>>mode) {
        assert((0<=mode && mode<=3) || (6<=mode && mode<=9));
        assert(grid>=16 && grid<=192 && grid%8==0);
        proof::Search search(grid,left,right,cells,index,factor,mode>=6?3:mode);
        search.cover.triangle=mode==6;
        search.cover.square=mode==9;
        search.local=mode==7;
        search.adaptive=mode==8 || mode==9;
        search.run(level);
        ++total;
    }
    assert(total>0);
    std::cout<<"BLOCKS "<<total<<std::endl;
}
