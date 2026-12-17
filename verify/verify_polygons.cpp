#include "contact_fan.hpp"
#include <iostream>

namespace proof {
struct Arc {
    int start,stop;
    int width() const {return stop-start;}
    bool operator<(Arc other) const {return std::tie(start,stop)<std::tie(other.start,other.stop);}
};
using Arcs=vector<Arc>;

struct Family {
    Arcs supports;
    array<Int,2> low={grid,grid},high={2*grid,2*grid};
    int fixed;
    int begin=0,end=0;
};

struct FewSides {
    Cover cover;
    Fan fan;
    Polygon base=circle(48);
    Cuts walls;
    int size,period,left,right,index,level,cells,factor,sides;
    int roots=0,nodes=0,discard=0,leaves=0,depth=0,refined=0;
    std::map<Polygon,int> estimates;
    FewSides(int divisions,int start,int end,int order,int threshold,int steps,int ratio,int maximum):
        cover(divisions,3),size(divisions),period(size*Cover::fine),left(start),right(end),index(order),level(threshold),cells(steps),factor(ratio),sides(maximum) {
        assert(1000<=left && left<right && right<=26000 && level>0 && level<4000*factor);
        assert(index==2 || index==4);
        assert(factor>=100 && factor<=120 && (sides==4 || sides==5));
        assert(divisions>=16 && divisions<=64 && divisions%8==0);
        for(int pos=0;pos<16;++pos) {
            Line line={cover.normal(pos*period/16),2*grid};
            walls.push_back(line);walls.push_back(line);
        }
        for(int sign:{-1,1})for(Point point:{Point{sign,0},Point{0,sign}}) {
            walls.push_back({point,2});walls.push_back({point,2});
        }
    }
    bool poles(Arcs arcs,Polygon &result) const {
        std::sort(arcs.begin(),arcs.end());
        int last=0;
        for(auto arc:arcs)last=max(last,arc.stop);
        last-=period;
        for(auto arc:arcs) {
            if(last<arc.start) {
                int limit=last+3*period/8;
                Point point=cover.pole(last,min(arc.start,limit));
                if(point.square()>4*grid*grid)return false;
                assert(arc.start<limit);
                for(auto other:result)if(point.dot(other)<-2*grid*grid)return false;
                result.push_back(point);
            }
            last=max(last,arc.stop);
        }
        return true;
    }
    bool moments(const Arcs &arcs) const {
        if(arcs.size()!=4)return true;
        struct Complex { Box real,imag; };
        vector<Complex> normals;
        Box real=0,imag=0;
        for(auto arc:arcs) {
            assert(arc.start/(period/4)==(arc.stop-1)/(period/4));
            auto first=cover.normal(arc.start),last=cover.normal(arc.stop);
            auto range=[](Int lower,Int upper){return Box(min(lower,upper)-4,max(lower,upper)+4);};
            Box horizontal=range(first.horizontal,last.horizontal),vertical=range(first.vertical,last.vertical);
            for(auto prev:normals) {
                real=real+prev.real*horizontal-prev.imag*vertical;
                imag=imag+prev.real*vertical+prev.imag*horizontal;
            }
            normals.push_back({horizontal,vertical});
        }
        return real.low<=0 && real.high>=0 && imag.low<=0 && imag.high>=0;
    }
    Arcs equilateral(int begin,int end) const {
        Arcs result={{begin,end}};
        for(int sign:{1,-1}) {
            auto turn=[&](int index,int side) {
                int pos=index+sign*(period/3)+side*2;
                Point first=cover.normal(index),last=cover.normal(pos);
                Box root=Box(1732050,1732051)/grid;
                static_assert(Int(1732050)*1732050<3*grid*grid && Int(1732051)*1732051>3*grid*grid);
                Box horizontal=-first.horizontal-sign*root*first.vertical;
                Box vertical=-first.vertical+sign*root*first.horizontal;
                assert((side*(horizontal*last.vertical-vertical*last.horizontal)).low>0);
                assert((horizontal*last.horizontal+vertical*last.vertical).low>0);
                return pos+(sign<0?period:0);
            };
            result.push_back({turn(begin,-1),turn(end,1)});
        }
        assert(result.back().stop<=period);
        return result;
    }
    Int support(Point point,Arc arc) const {
        Point first=cover.normal(arc.start),last=cover.normal(arc.stop);
        if(first.cross(point)>=0 && point.cross(last)>=0) {
            Int radius=Int(std::sqrt(double(point.square())))+1;
            assert(radius>0 && radius*radius>=point.square());
            return radius;
        }
        return ceil_ratio(max(point.dot(first),point.dot(last)),grid)+8;
    }
    Polygon clipped(const Polygon &corners,Arc arc,Int height) const {
        Polygon result;
        for(auto point:corners) {
            Int bound=support(point,arc);
            if(bound<=height) {result.push_back(point);continue;}
            for(int pos=-1;pos<int(corners.size());++pos) {
                Point other=pos<0?Point{0,0}:corners[pos];
                Int lower=support(other,arc);
                if(lower>=height)continue;
                Int den=bound-lower;
                auto coordinate=[&](Int first,Int second) {
                    Wide total=Wide(first)*(height-lower)+Wide(second)*(bound-height);
                    return Int(total*(grid-4)/(Wide(den)*grid));
                };
                Point trial={coordinate(point.horizontal,other.horizontal),coordinate(point.vertical,other.vertical)};
                if(trial.square()>grid*grid)result.push_back(trial);
            }
        }
        return result;
    }
    int improve(Polygon points) {
        if(points.empty())return level;
        points.insert(points.end(),base.begin(),base.end());
        auto polygon=hull(points);
        auto iter=estimates.find(polygon);
        if(iter==estimates.end()) {
            int result=fan.upper(polygon,left,(100*level+factor-1)/factor,index);
            iter=estimates.emplace(polygon,(result*factor+99)/100).first;
        }
        return iter->second;
    }
    bool test(const Outline &shape,int target,int count) const {
        Profile profile(shape,count,true);
        auto check=index==4 && left<2500?four_count:half_count;
        return check(profile.cells,profile.extent,Box(left)/1000,Box(right)/1000,Box(target)/10000,false,index,1)<index;
    }
    void go(Family &family,int step,int inherited) {
        ++nodes;
        depth=max(depth,step);
        auto arcs=family.supports;
        int fixed=family.fixed;
        if(fixed==3) {
            auto exact=equilateral(family.begin,family.end);
            std::copy(exact.begin(),exact.end(),arcs.begin());
        }
        Arcs contacts(arcs.begin(),arcs.begin()+fixed);
        Polygon corners;
        if(!moments(contacts) || !poles(contacts,corners)) {++discard;return;}
        Cuts cuts=walls;
        for(int pos=0;pos<int(arcs.size());++pos) {
            Int height=pos<fixed?grid:family.high[pos-fixed];
            if(height==2*grid)continue;
            for(int end:{arcs[pos].start,arcs[pos].stop})cuts.push_back({cover.normal(end),height});
        }
        auto shape=cover.outline(std::move(cuts));
        if(test(shape,inherited,cells)) {++leaves;return;}
        Polygon inside;
        if(fixed==sides)inside=corners;
        else {
            if(!poles(arcs,inside)) {++discard;return;}
            for(int pos=fixed;pos<sides;++pos) {
                corners=clipped(corners,arcs[pos],family.low[pos-fixed]);
                if(corners.size()>4)corners=hull(corners);
            }
            inside.insert(inside.end(),corners.begin(),corners.end());
        }
        int target=min(inherited,improve(inside));
        if(target<inherited && test(shape,target,cells)) {++leaves;return;}
        if(step>=3 && test(shape,target,2*cells)) {++leaves;++refined;return;}
        if(step>=9 && test(shape,target,4*cells)) {++leaves;++refined;return;}
        int choice=-1;
        double score=0;
        for(int pos=0;pos<int(arcs.size());++pos) {
            if(fixed==3 && pos>0 && pos<fixed)continue;
            auto arc=arcs[pos];
            if(arc.width()<2)continue;
            double span=arc.width()*6.283185307179586/period;
            double weight=1+.6*std::abs(cover.normal((arc.start+arc.stop)/2).vertical)/grid;
            if(pos>=fixed)weight*=.46;
            if(fixed==3 && pos==0)weight*=2;
            if(span*weight>score) {choice=pos;score=span*weight;}
        }
        if(step>=32 || nodes>500000) {
            std::cerr<<"limit "<<left<<" "<<right<<" nodes "<<nodes<<" depth "<<step<<"\n";
            std::exit(2);
        }
        int distance=-1;
        for(int pos=0;pos<sides-fixed;++pos) {
            Int span=family.high[pos]-family.low[pos];
            if(span>=1000 && span*.29>grid*score) {distance=pos;score=span*.29/grid;}
        }
        if(distance>=0) {
            Int low=family.low[distance],high=family.high[distance],mid=(low+high)/2;
            family.high[distance]=mid;go(family,step+1,target);family.high[distance]=high;
            family.low[distance]=mid;go(family,step+1,target);family.low[distance]=low;
        } else if(fixed==3 && choice==0) {
            int low=family.begin,high=family.end,mid=(low+high)/2;
            family.end=mid;go(family,step+1,target);family.end=high;
            family.begin=mid;go(family,step+1,target);family.begin=low;
        } else {
            assert(choice>=0);
            Arc original=arcs[choice];
            int mid=(original.start+original.stop)/2;
            family.supports[choice].stop=mid;go(family,step+1,target);family.supports[choice]=original;
            family.supports[choice].start=mid;go(family,step+1,target);family.supports[choice]=original;
        }
    }
    void run() {
        for(int fixed=sides;fixed>=3;--fixed) {
            Bins list;
            auto next=[&](auto &next,int start)->void {
                if(int(list.size())<(fixed==3?1:fixed)) {
                    for(int pos=start;pos<size;++pos) {
                        list.push_back(pos);next(next,pos);list.pop_back();
                    }
                    return;
                }
                for(int sign:{-1,1})for(int shift:{0,size/2}) {
                    Bins other;
                    for(int pos:list)other.push_back((sign*pos-(sign<0)+shift+size)%size);
                    std::sort(other.begin(),other.end());
                    if(other<list)return;
                }
                auto interval=[](int pos){return Arc{pos*Cover::fine,(pos+1)*Cover::fine};};
                Family family;
                family.fixed=fixed;
                if(fixed==3) {
                    auto arc=interval(list.front());
                    family.begin=arc.start;family.end=arc.stop;
                    family.supports.resize(3);
                } else for(int pos:list)family.supports.push_back(interval(pos));
                int divisions=8;
                auto extra=[&](auto &extra,int first)->void {
                    if(int(family.supports.size())==sides) {++roots;go(family,0,level);return;}
                    for(int pos=first;pos<divisions;++pos) {
                        family.supports.push_back({pos*period/divisions,(pos+1)*period/divisions});
                        extra(extra,pos);
                        family.supports.pop_back();
                    }
                };
                extra(extra,0);
            };
            next(next,0);
        }
        assert(nodes==2*(discard+leaves)-roots && leaves>0);
        std::cout<<"PASS "<<left<<" "<<right<<" grid "<<size<<" roots "<<roots<<" leaves "<<leaves
                 <<" slabs 0 discarded "<<discard<<" refined "<<refined<<" depth "<<depth<<" fan "<<estimates.size()<<std::endl;
    }
};
}

int main() {
    proof::check_environment();
    int left,right,level,size,cells,index,factor,mode,total=0;
    while(std::cin>>left>>right>>level>>size>>cells>>index>>factor>>mode) {
        proof::FewSides test(size,left,right,index,level,cells,factor,mode);
        test.run();
        ++total;
    }
    assert(total>0);
    std::cout<<"BLOCKS "<<total<<std::endl;
}
