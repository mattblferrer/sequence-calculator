#pragma once

// Engel, Pierce and greedy Egyptian expansions, for continued_fractions.cpp

#include "num/limits.hpp"
#include "num/num.hpp"

enum class UnitFractions { Engel, Pierce, Egyptian };

// The first terms of the expansion of a constant, in the language of constants.hpp
vector<Num> unit_fractions(const string &expression, UnitFractions kind, ll count, Limits &limits);

// How many terms are practical, if the constant has this many places
ll most_unit_fractions(const string &expression, UnitFractions kind, ll places);
