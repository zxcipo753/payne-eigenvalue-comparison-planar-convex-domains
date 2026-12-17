#pragma once
#include "contact_fan.hpp"
#include "compact_count.hpp"
#include <unordered_map>

namespace proof {
struct CompactFan {
    static constexpr int side=Fan::side,trace=2*side+1;
    static constexpr int ticks=100;
    struct Piece {
        Compact<trace> matrix;
        int negative;
    };
    struct Key {
        Point start,end;
        int level,span;
        bool operator==(const Key &other) const {
            return start==other.start && end==other.end && level==other.level && span==other.span;
        }
    };
    struct Hash {
        size_t operator()(const Key &key) const {
            size_t value=key.start.horizontal;
            for(Int term:{key.start.vertical,key.end.horizontal,key.end.vertical,Int(key.level),Int(key.span)})
                value=(value+size_t(term))*0x9e3779b97f4a7c15ULL;
            return value^(value>>32);
        }
    };
    std::unordered_map<Key,Piece,Hash> cache;
    int left;
    Polygon base;
    std::map<Point,int> ids;
    Fan fan;
    explicit CompactFan(int axis,int divisions):left(axis),base(circle(divisions)) {
        assert(1000<=left && left<=3000);
        for(int pos=0;pos<divisions;++pos)ids[base[pos]]=pos;
    }
    Piece triangle(Point start,Point end,int level) const {
        auto part=Fan::Tri<Box>(start,end,1/(Box(left)/1000*left/1000));
        Form<Fan::block> matrix;
        Box scaled=Box(level)/10000*part.area;
        for(int row=0;row<Fan::block;++row)for(int col=row;col<Fan::block;++col) {
            const auto &entry=fan.local[row][col];
            matrix.add(row,col,part.first*entry[0]+part.mixed*entry[1]+part.last*entry[2]-scaled*entry[3],1);
        }
        Piece result;
        result.negative=matrix.eliminate<1>(0,Fan::inner,Fan::block);
        for(int row=0;row<trace;++row)for(int col=row;col<trace;++col)
            result.matrix.data[row][col]=matrix.value[row+Fan::inner][col+Fan::inner];
        return result;
    }
    static Piece join(const Piece &first,const Piece &last) {
        constexpr int size=3*side+1;
        Compact<size> form;
        double bound=0;
        for(int part=0;part<2;++part) {
            auto address=[&](int pos) {
                if(pos==trace-1)return size-1;
                if(part==0)return pos<side?pos+side:pos-side;
                return pos<side?pos:pos+side;
            };
            const auto &data=(part?last:first).matrix.data;
            for(int row=0;row<trace;++row)for(int col=row;col<trace;++col) {
                int firstpos=address(row),lastpos=address(col);
                form.data[min(firstpos,lastpos)][max(firstpos,lastpos)]+=data[row][col];
                bound=max(bound,std::abs(data[row][col]));
            }
        }
        for(int row=0;row<size;++row)form.data[row][row]=up(form.data[row][row]+(bound*0x1p-47+0x1p-300));
        Piece result;
        result.negative=first.negative+last.negative+form.sweep<1,side>(bound*2.001+0x1p-240);
        for(int row=0;row<trace;++row)for(int col=row;col<trace;++col)
            result.matrix.data[row][col]=form.data[row+side][col+side];
        return result;
    }
    static int close(const Piece &piece) {
        Form<side+1> matrix;
        auto address=[](int pos){return pos==trace-1?side:pos%side;};
        for(int row=0;row<trace;++row)for(int col=row;col<trace;++col) {
            int first=address(row),last=address(col);
            int factor=first==last && row!=col?2:1;
            matrix.add(first,last,Box(piece.matrix.data[row][col])*factor,1);
        }
        return piece.negative+matrix.eliminate<1>(0,side+1,side+1);
    }
    const Piece &get(Key key) {
        if(auto iter=cache.find(key);iter!=cache.end())return iter->second;
        Piece result;
        if(key.span<=1)result=triangle(key.start,key.end,key.level);
        else {
            int offset=key.span/2;
            Point mid=base[(ids.at(key.start)+offset)%base.size()];
            result=join(get({key.start,mid,key.level,offset}),get({mid,key.end,key.level,key.span-offset}));
        }
        return cache.emplace(key,result).first->second;
    }
    vector<Key> pieces(const Polygon &shape) const {
        vector<Key> list;
        Point first=shape.front();
        int last=ids.count(first)?ids.at(first):-1,span=0;
        for(int pos=1;pos<=int(shape.size());++pos) {
            Point point=shape[pos%shape.size()];
            auto iter=ids.find(point);
            int next=iter==ids.end()?-1:iter->second;
            if(last>=0 && next==(last+1)%int(base.size()))++span;
            else {
                if(span)list.push_back({first,base[last],0,span});
                list.push_back({shape[pos-1],point,0,0});
                span=0;first=point;
            }
            last=next;
        }
        if(span)list.push_back({first,base[last],0,span});
        assert(!list.empty());
        return list;
    }
    int count(const vector<Key> &list,int level) {
        auto part=[&](Key key)->const Piece& {key.level=level;return get(key);};
        Piece result=part(list.front());
        for(size_t pos=1;pos<list.size();++pos)result=join(result,part(list[pos]));
        return close(result);
    }
    int upper(const Polygon &shape,int level,int index) {
        auto list=pieces(shape);
        int top=level/ticks;
        int low=max(0,top-128),high=top+1;
        while(high>low+1) {
            int mid=(low+high)/2;
            if(count(list,mid*ticks)>index)high=mid;else low=mid;
        }
        return min(level,high*ticks);
    }
};
}
