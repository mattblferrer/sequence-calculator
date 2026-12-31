#pragma once

// Grids and tilings, the family GT. Only for use in src/native.

#include "native/native.hpp"

vector<NativeSequence> matrix_counts();                // matrix_counts.cpp
vector<NativeSequence> matrices_up_to_permutations();  // matrix_symmetry.cpp

// grid_paths.cpp: paths and cycles in a grid with a fixed width
struct GridPaths {
    enum Kind { HAMILTONIAN, ANY, EDGE_DISJOINT };  // through each point once, at most once, or as often as the edges allow
    int width;
    int start, end;  // points in the first and in the last layer, or -1 for cycles, which have to be Hamiltonian
    Kind kind;
};
vector<BigInt> count_grid_paths(const GridPaths &paths, ll layers, Limits &limits);  // in 1, 2, ..., "layers" layers
vector<NativeSequence> grid_paths();

// grids.cpp: arrays with a condition on neighbors or blocks, such as "rows=n;columns=3;values=0..1;each=count(h+v:y=x)<2"
NativeSequence grid_sequence(int id, ll offset, ll largest, const string &rule);
