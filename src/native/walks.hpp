#pragma once

// Walks and paths on lattices, the family WL. Only for use in src/native.

#include "native/native.hpp"

// walks.cpp: walks with a given set of steps, such as "steps=1 0 -1;region=x>=0;end=x=0". See there for the rules.
NativeSequence walk_sequence(int id, ll offset, ll largest, const string &rule);

// strip_paths.cpp: G x P_n, where G has the points 0, 1, ... and these edges
// a(n) is the number of Hamiltonian paths, for n >= 1
NativeSequence hamiltonian_path_sequence(int id, ll largest, int points, const vector<pair<int, int>> &edges, const string &name);
// a(n) is the number of self-avoiding walks with n steps from a point of G x Z, for n >= 0
NativeSequence strip_walk_sequence(int id, ll largest, int points, const vector<pair<int, int>> &edges, int start, const string &name);

vector<NativeSequence> self_avoiding_walks();  // self_avoiding_walks.cpp
