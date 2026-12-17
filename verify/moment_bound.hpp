#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <limits>
#include <vector>

#if defined(__FAST_MATH__) || defined(NDEBUG)
#error Use assertions and ordinary IEEE arithmetic
#endif

namespace proof {
using std::array;
using std::vector;
using std::min;
using std::max;
using Int=long long;
using Wide=__int128;
constexpr Int grid=1000000;
constexpr double bound=0x1p380;

inline void check_environment() {
    static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53);
    assert(std::fegetround()==FE_TONEAREST);
    volatile double tiny=0x1p-1022;
    assert(tiny*.5==0x1p-1023);
}

inline double down(double value) {
    return value-(std::abs(value)*0x1p-51+0x1p-900);
}
inline double up(double value) {
    return value+(std::abs(value)*0x1p-51+0x1p-900);
}
struct Box {
    double low,high;
    Box():low(0),high(0) {}
    Box(double exact):low(exact),high(exact) {}
    Box(double left,double right):low(left),high(right) {}
    Box operator-() const {return {-high,-low};}
    friend Box operator+(Box first,Box second) {return {down(first.low+second.low),up(first.high+second.high)};}
    friend Box operator-(Box first,Box second) {return first+(-second);}
    friend Box operator*(Box first,Box second) {
        double left=first.low*second.low,right=first.high*second.high;
        double mid=first.low*second.high,other=first.high*second.low;
        return {down(min(min(left,right),min(mid,other))),up(max(max(left,right),max(mid,other)))};
    }
    friend Box operator/(Box first,Box second) {
        assert(second.low>0 || second.high<0);
        return first*Box(down(1/second.high),up(1/second.low));
    }
};

template<int size>
struct Form {
    double value[size][size]={};
    void add(int row,int col,Box term,int sign) {
        if(row>col)std::swap(row,col);
        Box result=value[row][col]+term;
        assert(result.low>=-bound && result.high<=bound && result.low<=result.high);
        if(row==col) {
            value[row][row]=sign>0?result.high:result.low;
            return;
        }
        value[row][col]=result.low;
        double error=sign*up(result.high-result.low);
        for(int index:{row,col}) {
            double diag=value[index][index]+error;
            value[index][index]=sign>0?up(diag):down(diag);
        }
    }
    template<int sign>
    int eliminate(int begin,int end,int stop) {
        int negative=0;
        for(int pivot=begin;pivot<end;++pivot) {
            double &diag=value[pivot][pivot];
            assert(std::abs(diag)<bound);
            if(diag==0)diag=sign*0x1p-120;
            if(diag<0)++negative;
            for(int row=pivot+1;row<stop;++row) {
                double ratio=value[pivot][row]/diag;
                assert(std::abs(ratio)<bound);
                double error=0;
                for(int col=row;col<stop;++col) {
                    double original=value[row][col],change=ratio*value[pivot][col];
                    assert(std::abs(original)<bound && std::abs(change)<bound);
                    value[row][col]=original-change;
                    error=max(error,max(std::abs(original),std::abs(change)));
                }
                double charge=sign*(error*0x1p-48+0x1p-580);
                for(int col=row;col<stop;++col) {
                    double next=value[col][col]+charge;
                    value[col][col]=sign>0?up(next):down(next);
                }
                double next=value[row][row]+(stop-row)*charge;
                value[row][row]=sign>0?up(next):down(next);
            }
        }
        return negative;
    }
};

struct Sector {
    Box base,linear,second,cross;
    Sector scaled(Box factor) const {return {factor*base,factor*linear,factor*second,factor*cross};}
    Sector operator+(const Sector &other) const {
        return {base+other.base,linear+other.linear,second+other.second,cross+other.cross};
    }
    Sector reduce(Box factor) const {
        Box det=(base*second-cross*cross)/5;
        Box denom=1+factor*(base+second/5+factor*det);
        Box middle=1+factor*linear/3;
        assert(denom.low>0 && middle.low>0 && (1+factor*base).low>0);
        return {(base+factor*det)/denom,linear/middle,(second+5*factor*det)/denom,cross/denom};
    }
    Sector reduce_pair(Box factor,int start) const {
        int first=2*start+1,last=first+4;
        Box det=(base*second-cross*cross)/(first*last);
        Box denom=1+factor*(base/first+second/last+factor*det);
        assert(denom.low>0 && (first+factor*base).low>0);
        return {(base+first*factor*det)/denom,0,(second+last*factor*det)/denom,cross/denom};
    }
};

inline Box eliminate_tail(Box parameter,int offset,int index) {
    int leading=3-offset;
    int last=index+18;
    Box value=leading*(2*last+1)-parameter*(Box(1)/(2*last-1)+Box(2)/(2*last+3));
    for(int step=last-2;step>=index;step-=2) {
        Box edge=parameter/(2*step+3);
        assert(value.low>0);
        value=leading*(2*step+1)-parameter/(2*step-1)-edge-edge*edge/value;
    }
    return value;
}

inline Sector section(Box parameter,int offset,int mode) {
    int index=offset+int(mode==2);
    Box tail=eliminate_tail(parameter,offset,index+2);
    Box mixed=parameter/(2*index+3);
    Box diag=(3-offset)*(2*index+1)-parameter/(2*index-1)-mixed;
    int base=offset==1?1:3,coeff=offset==1?1:10,scale=offset==1?3:15,final=offset==1?5:35;
    Box middle=0;
    if(mode==0)middle=scale*scale*eliminate_tail(parameter,offset,offset+1);
    if(mode==2) {base=scale;coeff=offset==1?3:42;final=offset==1?7:63;}
    return {base*base*diag+2*base*coeff*mixed+coeff*coeff*tail,middle,
            final*final*tail,(base*mixed+coeff*tail)*final};
}

struct SliceTable {
    Sector values[2][1025];
    explicit SliceTable(int mode=0) {
        for(int pos=0;pos<=(mode?1024:768);++pos)for(int index=0;index<2;++index)
            values[index][pos]=section(Box(pos)*.0625,index+1,mode);
    }
    Sector get(Box param,int index) const {
        double level=param.high*16;
        assert(0<=level && level<1024);
        int slot=int(level);
        Box relative=Box(level)-slot;
        return values[index][slot].scaled(1-relative)+values[index][slot+1].scaled(relative);
    }
};

constexpr int bending[4][4]={{12,6,-12,6},{6,4,-6,2},{-12,-6,12,-6},{6,2,-6,4}};
constexpr int gradient[4][4]={{36,3,-36,3},{3,4,-3,-1},{-36,-3,36,-3},{3,-1,-3,4}};
constexpr int mass[4][4]={{156,22,54,-13},{22,4,13,-3},{54,13,156,-22},{-13,-3,-22,4}};

struct Cell {
    Int lower,upper;
};

inline int four_count(const vector<Cell> &cells,Int extent,Box left,Box right,Box level,bool odd,int stop,int mode) {
    static const SliceTable tables[2]={SliceTable(1),SliceTable(2)};
    Box length=right*extent/grid;
    Box step=length*(mode==1?2:1)/double(cells.size());
    Box change=right*right/(left*left)-1;
    Box extra=level-Box(197392)/10000/(length*length);
    Form<8> previous;
    bool first=true;
    int negative=0;
    for(auto cell:cells) {
        assert(cell.lower<cell.upper && cell.lower>=-2*grid && cell.upper<=2*grid);
        Box center=Box(cell.lower+cell.upper)/(2*grid);
        Box half=Box(max(Int(400000),cell.upper-cell.lower))/(2*grid);
        Box scale=1/half,shift=-center*scale;
        Box transform[4][4]={
            {1,0,0,0},
            {shift,scale,0,0},
            {1.5*shift*shift-.5,3*shift*scale,1.5*scale*scale,0},
            {2.5*shift*shift*shift-1.5*shift,(7.5*shift*shift-1.5)*scale,
             7.5*shift*scale*scale,2.5*scale*scale*scale}};
        Box ratio=step*step/(half*half);
        Box extra_cell=extra-Box(49348)/10000/(half*half);
        Box penalty=max(0.,(change*Box(max(0.,extra_cell.high))).high);
        if(((level+penalty)*half*half).high>=64 || ratio.high>1.1)return stop;
        Box weights[3][4][4]={};
        for(int start=0;start<2;++start) {
            Sector coeff=tables[start].get((level+penalty)*half*half,0).reduce_pair(ratio/28,start).scaled(ratio/30);
            Sector value=tables[start].get(level*half*half,1).reduce_pair(ratio*ratio/90,start).scaled(ratio*ratio/420);
            Sector principal={double(2*start+1),0,double(2*start+5),0};
            int idx=0;
            for(auto raw:{principal,coeff,value}) {
                Sector block=raw.scaled(scale);
                auto &lower=transform[start];
                auto &higher=transform[start+2];
                for(int row=0;row<=start+2;++row)for(int col=row;col<=start+2;++col) {
                    Box term=block.second*higher[row]*higher[col];
                    if(row<=start)term=term+block.cross*lower[row]*higher[col];
                    if(col<=start)term=term+block.cross*higher[row]*lower[col]+block.base*lower[row]*lower[col];
                    weights[idx][row][col]=weights[idx][row][col]+term;
                }
                ++idx;
            }
        }
        Form<16> matrix;
        for(int row=0;row<4;++row)for(int col=row;col<4;++col)
            for(int horiz=0;horiz<4;++horiz)for(int vert=horiz;vert<4;++vert) {
                Box entry=weights[0][horiz][vert]*bending[row][col]+weights[1][horiz][vert]*gradient[row][col]+weights[2][horiz][vert]*mass[row][col];
                matrix.add(row*4+horiz,col*4+vert,entry,-1);
                if(horiz!=vert && row!=col)matrix.add(row*4+vert,col*4+horiz,entry,-1);
            }
        if(first) {
            for(int fixed=0;fixed<8;++fixed)if(mode==1 || ((mode==0?fixed%4:0)+fixed/4+int(odd))%2) {
                for(int pos=0;pos<16;++pos)matrix.value[min(fixed,pos)][max(fixed,pos)]=0;
                matrix.value[fixed][fixed]=1;
            }
        } else {
            for(int row=0;row<8;++row)for(int col=row;col<8;++col)
                matrix.add(row,col,previous.value[row][col],-1);
        }
        negative+=matrix.eliminate<-1>(0,8,16);
        if(negative>=stop)return stop;
        for(int row=0;row<8;++row)for(int col=row;col<8;++col)previous.value[row][col]=matrix.value[row+8][col+8];
        first=false;
    }
    return negative;
}

inline int half_count(const vector<Cell> &cells,Int extent,Box left,Box right,Box level,bool odd,int stop,int mode) {
    static const SliceTable table;
    Box length=right*extent/grid;
    Box step=length*(mode==1?2:1)/double(cells.size());
    Box change=right*right/(left*left)-1;
    Box extra=level-Box(197392)/10000/(length*length);
    Form<6> previous;
    bool first=true;
    int negative=0;
    for(auto cell:cells) {
        assert(cell.lower<cell.upper && cell.lower>=-2*grid && cell.upper<=2*grid);
        Box center=Box(cell.lower+cell.upper)/(2*grid);
        Box half=Box(max(Int(right.high>15.1?480000:300000),cell.upper-cell.lower))/(2*grid);
        Box scale=1/half,shift=-center*scale;
        Box square=1.5*shift*shift-.5,linear=3*shift*scale,final=1.5*scale*scale;
        Box ratio=step*step/(half*half);
        Box extra_cell=extra-Box(49348)/10000/(half*half);
        Box penalty=max(0.,(change*Box(max(0.,extra_cell.high))).high);
        if(((level+penalty)*half*half).high>=48 || ratio.high>1.1)return stop;
        Sector coeff=table.get((level+penalty)*half*half,0).reduce(ratio/28).scaled(ratio/30);
        Sector value=table.get(level*half*half,1).reduce(ratio*ratio/90).scaled(ratio*ratio/420);
        Sector principal={1,3,5,0};
        Form<12> matrix;
        for(int row=0;row<4;++row)for(int col=row;col<4;++col) {
            Sector block=(principal.scaled(bending[row][col])+coeff.scaled(gradient[row][col])+value.scaled(mass[row][col])).scaled(scale);
            auto place=[&](int horiz,int vert,Box entry) {
                matrix.add(row*3+horiz,col*3+vert,entry,-1);
                if(horiz!=vert && row!=col)matrix.add(row*3+vert,col*3+horiz,entry,-1);
            };
            Box base=block.base,mid=block.linear,high=block.second,cross=block.cross;
            place(0,0,base+mid*shift*shift+high*square*square+2*cross*square);
            place(0,1,mid*shift*scale+(high*square+cross)*linear);
            place(0,2,(high*square+cross)*final);
            place(1,1,mid*scale*scale+high*linear*linear);
            place(1,2,high*linear*final);
            place(2,2,high*final*final);
        }
        if(first) {
            for(int fixed=0;fixed<6;++fixed)if(mode==1 || ((mode==0?fixed%3:0)+fixed/3+int(odd))%2) {
                for(int pos=0;pos<12;++pos)matrix.value[min(fixed,pos)][max(fixed,pos)]=0;
                matrix.value[fixed][fixed]=1;
            }
        } else {
            for(int row=0;row<6;++row)for(int col=row;col<6;++col)
                matrix.add(row,col,previous.value[row][col],-1);
        }
        negative+=matrix.eliminate<-1>(0,6,12);
        if(negative>=stop)return stop;
        for(int row=0;row<6;++row)for(int col=row;col<6;++col)previous.value[row][col]=matrix.value[row+6][col+6];
        first=false;
    }
    return negative;
}
}
