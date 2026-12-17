#pragma once
#include "moment_bound.hpp"
#include <tuple>

namespace proof {
inline Int floor_ratio(Wide num,Wide den) {
    assert(den>0);
    Wide value=num/den-(num<0 && num%den);
    assert(value>-(Wide(1)<<60) && value<(Wide(1)<<60));
    return Int(value);
}
inline Int ceil_ratio(Wide num,Wide den) {return -floor_ratio(-num,den);}
struct Point {
    Int horizontal,vertical;
    Int dot(Point other) const {return horizontal*other.horizontal+vertical*other.vertical;}
    Int cross(Point other) const {return horizontal*other.vertical-vertical*other.horizontal;}
    Point operator-() const {return {-horizontal,-vertical};}
    Point operator-(Point other) const {return {horizontal-other.horizontal,vertical-other.vertical};}
    bool operator<(Point other) const {return std::tie(horizontal,vertical)<std::tie(other.horizontal,other.vertical);}
    bool operator==(Point other) const {return horizontal==other.horizontal && vertical==other.vertical;}
    Int square() const {return dot(*this);}
};
using Polygon=vector<Point>;
inline Polygon hull(Polygon points) {
    std::sort(points.begin(),points.end());
    points.erase(std::unique(points.begin(),points.end()),points.end());
    Polygon out;
    for(int pass=0;pass<2;++pass) {
        size_t start=out.size();
        for(auto point:points) {
            while(out.size()>start+1 && (out.back()-out[out.size()-2]).cross(point-out.back())<=0)out.pop_back();
            out.push_back(point);
        }
        out.pop_back();
        std::reverse(points.begin(),points.end());
    }
    return out;
}
inline Polygon circle(int size) {
    assert(size>=8 && size<=8192 && size%8==0);
    Polygon result(size);
    for(int pos=0;pos<=size/8;++pos) {
        double angle=pos*6.283185307179586/size;
        Point point={std::llround((grid-2)*cos(angle)),std::llround((grid-2)*sin(angle))};
        result[pos]=point;
        result[size/4-pos]={point.vertical,point.horizontal};
    }
    for(int pos=size/4;pos<size;++pos) {
        auto point=result[pos-size/4];
        result[pos]={-point.vertical,point.horizontal};
    }
    for(int pos=0;pos<size;++pos) {
        Point point=result[pos];
        assert(point.square()<=grid*grid && point.square()>=(grid-4)*(grid-4));
        assert(point.cross(result[(pos+1)%size])>0);
        assert((result[(pos+size/4)%size]==Point{-point.vertical,point.horizontal}));
        assert((result[(size-pos)%size]==Point{point.horizontal,-point.vertical}));
        if(pos<=size/4)assert(point.horizontal>=0 && point.vertical>=0);
    }
    return result;
}

struct Line {
    Point normal;
    Int level;
};
struct Vertex {
    Int hor,vert,den;
    Wide distance(Line line) const {return Wide(hor)*line.normal.horizontal+Wide(vert)*line.normal.vertical-Wide(den)*line.level;}
    bool first_half() const {return vert>0 || (vert==0 && hor>=0);}
    bool operator<(Vertex other) const {
        if(first_half()!=other.first_half())return first_half();
        return Wide(hor)*other.vert>Wide(vert)*other.hor;
    }
    bool operator==(Vertex other) const {
        return Wide(hor)*other.den==Wide(den)*other.hor && Wide(vert)*other.den==Wide(den)*other.vert;
    }
};
using Outline=vector<Vertex>;
using Cuts=vector<Line>;
using Bins=vector<int>;

struct Cover {
    static constexpr int fine=32;
    int size,mode;
    bool triangle=false,square=false;
    Polygon normals;
    explicit Cover(int divisions,int symmetry):size(divisions),mode(symmetry),normals(circle(size*fine)) {
        normals.push_back(normals.front());
        if(mode==3)for(int pos=0;pos<size;++pos)
            assert(pole(pos*fine,(pos+3*size/8)*fine).square()>4*grid*grid);
    }
    Point reflect(Point point) const {
        if(mode==1)return {point.horizontal,-point.vertical};
        if(mode==2)return {-point.horizontal,point.vertical};
        if(mode==3)return point;
        return -point;
    }
    bool mirror_possible(const Bins &list) const {
        if(list.size()<2)return false;
        auto limits=[&](int pos) {
            Int low=normals[(pos+1)*fine].horizontal-4;
            Int high=normals[pos*fine].horizontal+4;
            return std::pair<Int,Int>(low,high);
        };
        if(-2*limits(list.front()).second*limits(list.back()).first<grid*grid)return false;
        for(int pos=1;pos<int(list.size());++pos) {
            auto prev=limits(list[pos-1]),curr=limits(list[pos]);
            if(prev.first>0 && curr.second<0 && -2*prev.first*curr.second>grid*grid)return false;
        }
        return true;
    }
    Point normal(int pos) const {
        int period=size*fine;
        return normals[(pos%period+period)%period];
    }
    Point pole(int first,int last) const {
        assert(first<last && last-first<=3*size*fine/8);
        Point start=normal(first),stop=normal(last);
        Int det=start.cross(stop);
        assert(det>0);
        Wide rhs=grid*(grid-8);
        Point result={Int(rhs*(stop.vertical-start.vertical)/det),
                      Int(rhs*(start.horizontal-stop.horizontal)/det)};
        assert(std::abs(result.horizontal)<=4*grid && std::abs(result.vertical)<=4*grid);
        assert(start.cross(result)>0 && result.cross(stop)>0);
        assert(max(start.dot(result),stop.dot(result))<=grid*(grid-4));
        return result;
    }
    bool general_possible(const Bins &list) const {
        if(list.empty())return false;
        array<Point,5> bounds;
        int prev=list.back()-size,total=0;
        for(int pos:list) {
            int start=(prev+1)*fine,stop=pos*fine;
            prev=pos;
            if(start==stop)continue;
            int limit=3*size*fine/8;
            Point point=pole(start,min(stop,start+limit));
            if(point.square()>4*grid*grid)return false;
            assert(stop-start<limit);
            for(int index=0;index<total;++index)if(bounds[index].dot(point)<-2*grid*grid)return false;
            bounds[total++]=point;
        }
        return true;
    }
    bool possible(const Bins &list) const {
        if(mode==3)return general_possible(list);
        if(mode)return mirror_possible(list);
        if(list.empty())return false;
        int prev=list.back()-size/2;
        for(int pos:list) {
            if(pos-prev-1>size/4)return false;
            prev=pos;
        }
        return true;
    }
    vector<Bins> triads() const {
        assert(mode==3 && size%24==0);
        const int count=size/12,turn=size/3;
        Box root=Box(1732050,1732051)/grid;
        static_assert(Int(1732050)*1732050<3*grid*grid && Int(1732051)*1732051>3*grid*grid);
        auto end=normal(count*fine+1);
        assert((root*end.vertical-end.horizontal).low>0 && end.horizontal>0);
        vector<Bins> result;
        for(int pos=0;pos<count;++pos) {
            for(int sign:{-1,1})for(int side:{-1,1}) {
                int edge=(pos+(side>0))*fine;
                Point first=normal(edge+(side>0 && pos+1==count));
                Point last=normal(edge+sign*turn*fine+side*2);
                Box horizontal=-first.horizontal-sign*root*first.vertical;
                Box vertical=-first.vertical+sign*root*first.horizontal;
                assert((side*(horizontal*last.vertical-vertical*last.horizontal)).low>0);
                assert((horizontal*last.horizontal+vertical*last.vertical).low>0);
            }
            result.push_back({pos,pos+turn,pos+2*turn});
        }
        return result;
    }
    vector<Bins> cases() const {
        if(triangle)return triads();
        vector<Bins> result;
        if(square) {
            auto diagonal=normal(size*fine/8);
            assert(mode==3 && diagonal.horizontal==diagonal.vertical && diagonal.horizontal>0);
            for(int pos=0;pos<size/8;++pos)
                result.push_back({pos,pos+size/4,pos+size/2,pos+3*size/4});
            return result;
        }
        Bins list;
        auto next=[&](auto &next,int start)->void {
            if(possible(list)) {
                if(mode==3) {
                    for(int sign:{-1,1})for(int shift:{0,size/2}) {
                        Bins other;
                        for(int pos:list)other.push_back((sign*pos-(sign<0)+shift+size)%size);
                        std::sort(other.begin(),other.end());
                        if(other<list)return;
                    }
                } else {
                    Bins reflected;
                    for(auto pos=list.rbegin();pos!=list.rend();++pos)reflected.push_back(size/2-1-*pos);
                    if(reflected<list)return;
                }
                for(int pos=0;pos<int(list.size());++pos) {
                    auto subset=list;
                    subset.erase(subset.begin()+pos);
                    if(possible(subset))return;
                }
                auto angles=list;
                if(mode==2)for(auto &index:angles)index+=size/4;
                result.push_back(angles);
                return;
            }
            if(list.size()==(mode==3?5u:3u))return;
            for(int pos=start;pos<(mode==3?size:size/2);++pos) {
                if(mode==3 && list.empty() && pos>=size/4)break;
                if(mode==3 && !list.empty() && pos-start>=3*size/8)break;
                list.push_back(pos);next(next,pos+1);list.pop_back();
            }
        };
        next(next,0);
        return result;
    }
    bool contact(Cuts &cuts,int index,const Polygon &inside) const {
        int pad=triangle?(index<size/3?1:2):0;
        int start=index*fine-pad,stop=(index+1)*fine+pad,first=stop,last=start;
        for(int pos=start;pos<stop;++pos) {
            bool allowed=true;
            Point begin=triangle?normal(pos):normals[pos];
            Point end=triangle?normal(pos+1):normals[pos+1];
            for(auto trial:inside)for(auto point:{trial,reflect(trial)}) {
                Int left=point.dot(begin),right=point.dot(end);
                if(min(left,right)>grid*grid) {allowed=false;break;}
            }
            if(allowed) {first=min(first,pos);last=max(last,pos+1);}
        }
        if(first>=last)return false;
        cuts.push_back({normal(first),grid});cuts.push_back({normal(last),grid});
        return true;
    }
    bool separation(Cuts &cuts,Point outside,const Polygon &inside) const {
        assert(outside.square()>grid*grid && outside.square()<=4*grid*grid);
        Int radius=Int(std::sqrt(double(outside.square()-grid*grid)))+1;
        assert(radius>0 && radius<=2*grid && radius*radius>=outside.square()-grid*grid);
        Int first=-radius,last=radius;
        for(auto point:inside)for(auto check:{point,reflect(point)}) {
            Int slope=outside.cross(check);
            Int level=outside.dot(outside-check);
            if(!slope && level<0)return false;
            if(slope>0 && Wide(slope)*last>Wide(grid)*level) {
                if(Wide(slope)*first>Wide(grid)*level)return false;
                last=ceil_ratio(Wide(grid)*level,slope);
            }
            if(slope<0 && Wide(slope)*first>Wide(grid)*level) {
                if(Wide(slope)*last>Wide(grid)*level)return false;
                first=floor_ratio(-Wide(grid)*level,-slope);
            }
        }
        for(Int pos:{first,last}) {
            Point normal={outside.horizontal-floor_ratio(pos*outside.vertical,grid),
                          outside.vertical+floor_ratio(pos*outside.horizontal,grid)};
            cuts.push_back({normal,ceil_ratio(outside.square(),grid)+4});
        }
        return true;
    }
    bool gaps(Cuts &cuts,const Polygon &inside) const {
        int period=size*fine,limit=3*period/8;
        using Arc=std::pair<int,int>;
        vector<Arc> forbidden,merged;
        for(auto point:inside) {
            assert(point.square()>grid*grid && point.square()<=4*grid*grid);
            double angle=atan2(double(point.vertical),double(point.horizontal));
            double half=acos(grid/sqrt(double(point.square())));
            double scale=period/6.283185307179586;
            int first=int(std::ceil((angle-half)*scale))+period;
            int last=int(std::floor((angle+half)*scale))+period;
            while(first<last && point.dot(normal(first))<=grid*grid)++first;
            while(last>first && point.dot(normal(last))<=grid*grid)--last;
            if(first==last)continue;
            assert(first>=0 && last-first>0 && last-first<period/2);
            assert(normal(first).cross(normal(last))>0);
            assert(min(point.dot(normal(first)),point.dot(normal(last)))>grid*grid);
            forbidden.push_back({first%period,first%period+(last-first)});
        }
        std::sort(forbidden.begin(),forbidden.end());
        for(auto arc:forbidden) {
            if(merged.empty() || merged.back().second<arc.first)merged.push_back(arc);
            else merged.back().second=max(merged.back().second,arc.second);
        }
        while(merged.size()>1 && merged.front().first+period<=merged.back().second) {
            merged.front().first=merged.back().first-period;
            merged.front().second=max(merged.front().second,merged.back().second-period);
            merged.pop_back();
        }
        Polygon bounds=inside;
        for(auto [first,last]:merged)bounds.push_back(pole(first,min(last,first+limit)));
        auto impossible=[&](Point point) {
            if(point.square()>4*grid*grid)return true;
            for(auto other:bounds)if(point.dot(other)< -2*grid*grid)return true;
            return false;
        };
        for(auto point:bounds)if(impossible(point))return false;
        for(int pos=int(inside.size());pos<int(bounds.size());++pos) {
            Line line={-bounds[pos],2*grid};
            cuts.push_back(line);cuts.push_back(line);
        }
        for(auto arc:merged) {
            int first=arc.first,last=arc.second;
            assert(last-first<limit);
            for(int sign:{-1,1}) {
                int low=0,high=limit-(last-first);
                auto blocked=[&](int step){
                    return impossible(pole(first-(sign<0?step:0),last+(sign>0?step:0)));
                };
                assert(blocked(high));
                while(high>low+1) {
                    int mid=(high+low)/2;
                    if(blocked(mid))high=mid;else low=mid;
                }
                int edge=sign<0?first:last;
                assert(blocked(high) && high<period/2);
                cuts.push_back({normal(edge),grid});cuts.push_back({normal(edge+sign*high),grid});
            }
        }
        return true;
    }
    Outline outer(const Bins &bins,const Polygon &inside,const Polygon &excluded) const {
        Cuts cuts={{{1,0},2},{{1,0},2},{{0,1},2},{{0,1},2}};
        if(mode) {
            cuts.push_back({{-1,0},2});cuts.push_back({{-1,0},2});
            cuts.push_back({{0,-1},2});cuts.push_back({{0,-1},2});
            if(mode==3) {
                if(!gaps(cuts,inside))return {};
            } else {
                Point normal=mode==1?Point{0,grid}:Point{grid,0};
                constexpr Int limit=1732051;
                static_assert(limit*limit>=3*grid*grid);
                cuts.push_back({normal,limit});cuts.push_back({normal,limit});
            }
            int step=size*fine/16;
            for(int pos=0;pos<=(mode==3?15:8);++pos) {
                auto point=normals[(pos+4*(mode==2))*step];
                cuts.push_back({point,2*grid});cuts.push_back({point,2*grid});
            }
        }
        for(auto pos:bins)if(!contact(cuts,pos,inside))return {};
        for(auto point:excluded)if(!separation(cuts,point,inside))return {};
        return outline(std::move(cuts));
    }
    Outline outline(Cuts cuts) const {
        assert(cuts.size()%2==0);
        int pairs=cuts.size()/2;
        for(int pos=0;pos<2*pairs;++pos) {
            auto line=cuts[pos];
            assert(std::abs(line.normal.horizontal)<=7*grid && std::abs(line.normal.vertical)<=7*grid);
            assert(line.level>0 && line.level<=5*grid);
            if(mode!=3)cuts.push_back({reflect(line.normal),line.level});
        }
        Outline vertices;
        int total=int(cuts.size());
        for(int first=0;first<2*pairs;++first)for(int second=first+1;second<total;++second) {
            auto left=cuts[first],right=cuts[second];
            Int denom=left.normal.cross(right.normal);
            if(!denom)continue;
            Int hor=left.level*right.normal.vertical-right.level*left.normal.vertical;
            Int vert=right.level*left.normal.horizontal-left.level*right.normal.horizontal;
            int sign=denom<0?-1:1;
            Vertex point={hor*sign,vert*sign,denom*sign};
            if(point.distance(cuts[first^1])<0 || point.distance(cuts[second^1])<0)continue;
            bool valid=true;
            for(int pos=0;pos<total;pos+=2) {
                if(point.distance(cuts[pos])>0 && point.distance(cuts[pos+1])>0) {valid=false;break;}
            }
            if(valid) {
                vertices.push_back(point);
                if(mode!=3) {
                    auto reflected=reflect({point.hor,point.vert});
                    vertices.push_back({reflected.horizontal,reflected.vertical,point.den});
                }
            }
        }
        std::sort(vertices.begin(),vertices.end());
        vertices.erase(std::unique(vertices.begin(),vertices.end()),vertices.end());
        assert(vertices.size()>=4);
        return vertices;
    }
};

struct Profile {
    Int extent=0;
    vector<Cell> cells;
    Profile(const Outline &vertices,int count,bool full=false):cells(count*(full?2:1),{3*grid,-3*grid}) {
        assert(count>=4 && count<=1024);
        Int right=0,left=0;
        for(auto point:vertices) {
            right=max(right,ceil_ratio(Wide(point.hor)*grid,point.den));
            left=max(left,ceil_ratio(-Wide(point.hor)*grid,point.den));
        }
        Int shift=full?(right-left)/2:0;
        extent=max(right-shift,left+shift);
        assert(extent>0 && extent<=2*grid);
        Vertex prev=vertices.back();
        for(auto vertex:vertices) {
            assert(Wide(prev.hor)*vertex.vert>Wide(prev.vert)*vertex.hor);
            Int start=floor_ratio(Wide(prev.hor)*grid,prev.den)-shift;
            Int stop=floor_ratio(Wide(vertex.hor)*grid,vertex.den)-shift;
            Int first=floor_ratio(Wide(prev.vert)*grid,prev.den);
            Int last=floor_ratio(Wide(vertex.vert)*grid,vertex.den);
            if(stop<start) {std::swap(start,stop);std::swap(first,last);}
            int begin=max(Int(full?-count:0),floor_ratio(count*start,extent)-1);
            int end=min(Int(count-1),ceil_ratio(count*(stop+1),extent));
            for(int pos=begin;pos<=end;++pos) {
                Int left=max(Int(0),pos*extent-count*(start+1));
                Int right=min(count*(stop-start),(pos+1)*extent-count*start);
                if(left>right)continue;
                Int low=first,high=first+1;
                if(start<stop) {
                    if(first>last)std::swap(left,right);
                    low+=floor_ratio(left*(last-first),count*(stop-start));
                    high+=ceil_ratio(right*(last-first),count*(stop-start));
                } else {low=min(first,last);high=max(first,last)+1;}
                auto &cell=cells[pos+(full?count:0)];
                cell.lower=min(low,cell.lower);
                cell.upper=max(high,cell.upper);
            }
            prev=vertex;
        }
        for(auto &cell:cells) {
            cell.lower=max(-2*grid,cell.lower);cell.upper=min(2*grid,cell.upper);
            assert(cell.lower<cell.upper);
        }
    }
};
}
