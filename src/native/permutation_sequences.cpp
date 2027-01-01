// The sequences of PW-1, which are in other files.

#include "native/words.hpp"

vector<NativeSequence> permutation_table() {
    vector<NativeSequence> all;
    for (auto some : {permutation_counts})
        for (NativeSequence &sequence : some()) all.push_back(std::move(sequence));
    return all;
}
