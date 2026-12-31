#pragma once

// Grids and tilings, the family GT. Only for use in src/native.

#include "native/native.hpp"

// grids.cpp: arrays with a condition on neighbors or blocks, such as "rows=n;columns=3;values=0..1;each=count(h+v:y=x)<2"
NativeSequence grid_sequence(int id, ll offset, ll largest, const string &rule);
