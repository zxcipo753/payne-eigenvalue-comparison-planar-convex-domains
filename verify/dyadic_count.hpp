#pragma once
#include "compact_count.hpp"

namespace proof {
struct Dyadic {
    double base,linear,second,cross;
    static Dyadic lower(Sector box) {
        auto round=[](Box term){
            double entry=std::floor(term.low*0x1p24)*0x1p-24;
            assert(entry<=term.low && term.high<=entry+0x1p-23 && std::abs(entry)<32767.);
            return entry;
        };
        return {round(box.base)-0x1p-23,round(box.linear),round(box.second)-0x1p-23,round(box.cross)};
    }
    Dyadic interpolate(Dyadic other,double fraction) const {
        double complement=1-fraction;
        return {base*complement+other.base*fraction,linear*complement+other.linear*fraction,
                second*complement+other.second*fraction,cross*complement+other.cross*fraction};
    }
};

struct Reduced {
    static constexpr int rows=4*17,cols=16*40+1;
    struct Pair {Dyadic slope,value;};
    double limits[rows];
    Pair table[rows][cols];
    Reduced() {
        SliceTable source;
        for(int pos=0;pos<rows;++pos) {
            double limit=std::ldexp(4+pos%4,pos/4-21);
            limits[pos]=limit;
            for(int index=0;index<cols;++index) {
                auto &out=table[pos][index];
                out.slope=Dyadic::lower(source.values[0][index].reduce(Box(limit)/28));
                out.value=Dyadic::lower(source.values[1][index].reduce(Box(limit)*limit/90));
            }
        }
    }
    int lookup(double ratio) const {
        int exponent;
        double fraction=std::frexp(ratio,&exponent);
        int pos=max(0,4*(exponent+18)+int(fraction*8)-3);
        assert(pos>=rows || limits[pos]>=ratio);
        return pos;
    }
    Dyadic get(int row,int column,bool slope) const {
        int index=column>>11;
        assert(row>=0 && row<rows && column>=0 && index<cols-1);
        const Pair &first=table[row][index],&last=table[row][index+1];
        return (slope?first.slope:first.value).interpolate(slope?last.slope:last.value,(column%2048)*0x1p-11);
    }
};

struct Weights {
    double term[6];
    double bound;
    Weights(Dyadic source,double factor,double shift,double unit,double square,double linear,double last) {
        auto [base,mid,top,cross]=source;
        double mixed=top*square+cross;
        term[0]=factor*(base+mid*shift*shift+(mixed+cross)*square);
        term[1]=factor*(mid*shift*unit+mixed*linear);
        term[2]=factor*mixed*last;
        term[3]=factor*(mid*unit*unit+top*linear*linear);
        term[4]=factor*top*linear*last;
        term[5]=factor*top*last*last;
        double small=max(std::abs(shift),unit);
        double large=max(max(std::abs(linear),last),square+1.);
        bound=factor*(std::abs(base)+std::abs(mid)*small*small+std::abs(top)*large*large+2*std::abs(cross)*large);
    }
};

inline int dyadic_count(const vector<Cell> &cells,Int extent,Box left,Box right,Box level,int stop) {
    static const Reduced table;
    Box length=right*extent/grid;
    Box step=length*2/double(cells.size());
    Box change=right*right/(left*left)-1;
    Box extra=level-Box(197392)/10000/(length*length);
    assert(length.low>=1 && length.high<=8 && step.low>=0x1p-12 && step.high<=.5);
    assert(level.low>0 && level.high<=20 && change.low>=0 && change.high<1);
    double squarestep=(step*step).high;
    assert(squarestep<=(step*step).low*(1+0x1p-44));
    Compact<6> previous;
    bool first=true;
    int negative=0;
    for(auto cell:cells) {
        assert(cell.lower<cell.upper && cell.lower>=-2*grid && cell.upper<=2*grid);
        double width=max(Int(400000),cell.upper-cell.lower);
        double half=width/(2*grid),unit=(2*grid)/width,shift=-(cell.lower+cell.upper)/width;
        double square=1.5*shift*shift-.5,linear=3*shift*unit,last=1.5*unit*unit;
        double ratio=squarestep*unit*unit;
        int row=table.lookup(ratio*(1+0x1p-48));
        double penalty=change.high*max(0.,extra.high-4.9348*unit*unit);
        auto upper=[&](double value){return int((value*half*half+1e-9)*32768)+1;};
        int slope=upper(level.high+penalty),masslevel=upper(level.high);
        if(row>=table.rows || slope>=40*32768)return stop;
        Weights principal({1,3,5,0},unit,shift,unit,square,linear,last);
        Weights coeff(table.get(row,slope,true),unit*ratio/30,shift,unit,square,linear,last);
        Weights value(table.get(row,masslevel,false),unit*ratio*ratio/420,shift,unit,square,linear,last);
        double prior=0;
        for(int row=0;row<6;++row)for(int col=row;col<6;++col)prior=max(prior,std::abs(previous.data[row][col]));
        double lower=36*coeff.bound+156*value.bound;
        double norm=12*principal.bound+lower+prior;
        double charge=13*((12*principal.bound)*0x1p-48+lower*0x1p-42+prior*0x1p-51)+0x1p-340;
        Compact<12> matrix;
        for(int row=first?2:0;row<4;++row)for(int col=row;col<4;++col) {
            int pos=0;
            for(int horiz=0;horiz<3;++horiz)for(int vert=horiz;vert<3;++vert) {
                double entry=principal.term[pos]*bending[row][col]+coeff.term[pos]*gradient[row][col]+value.term[pos]*mass[row][col];
                matrix.data[row*3+horiz][col*3+vert]=entry;
                if(horiz!=vert && row!=col)matrix.data[row*3+vert][col*3+horiz]=entry;
                ++pos;
            }
        }
        if(!first)for(int row=0;row<6;++row)for(int col=row;col<6;++col)
            matrix.data[row][col]+=previous.data[row][col];
        for(int row=0;row<12;++row)matrix.data[row][row]=down(matrix.data[row][row]-charge);
        if(!first)negative+=matrix.sweep<-1,6>((norm+charge)*1.00001+0x1p-240);
        if(negative>=stop)return stop;
        for(int row=0;row<6;++row)for(int col=row;col<6;++col)previous.data[row][col]=matrix.data[row+6][col+6];
        first=false;
    }
    return negative;
}
}
