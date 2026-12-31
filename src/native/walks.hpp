#pragma once

// Walks and paths on lattices, the family WL. Only for use in src/native.

#include "native/native.hpp"

// walks.cpp: walks with a given set of steps, such as "steps=1 0 -1;region=x>=0;end=x=0". See there for the rules.
NativeSequence walk_sequence(int id, ll offset, ll largest, const string &rule);
