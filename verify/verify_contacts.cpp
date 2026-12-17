#include "contact_cover.hpp"
#include <iostream>

int main() {
    proof::check_environment();
    for(int size:{24,32,40}) {
        proof::Cover cover(size,3);
        auto cases=cover.cases();
        std::cout<<size<<" "<<cases.size()<<"\n";
        for(int pos=0;pos<size;++pos) {
            auto point=cover.normal(pos*proof::Cover::fine);
            std::cout<<point.horizontal<<" "<<point.vertical<<"\n";
        }
        for(const auto &bins:cases) {
            for(int pos:bins)std::cout<<pos<<" ";
            std::cout<<"\n";
        }
    }
}
