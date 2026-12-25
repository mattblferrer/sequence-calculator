// The files in web/data/tables: one line for each sequence that a general algorithm computes from a few parameters.
//
//     A000073 0 recurrence proven 1,1,1 0,0,1
//     A006172 0 formula - 1+F(2*n+1)+(-1)^n*L(n)
//
// First the A-number, its offset and the kind. What follows depends on the kind.

#include <sstream>

#include "native/native.hpp"

vector<Num> read_numbers(const string &text) {
    vector<Num> numbers;
    istringstream items(text);
    for (string item; getline(items, item, ',');) numbers.push_back(Num(item));
    return numbers;
}

NativeSequence read_table_row(const string &line) {
    try {
        istringstream words(line);
        string id, kind;
        ll offset;
        if (!(words >> id >> offset >> kind) || id.size() != 7)
            throw runtime_error("it needs an A-number and an offset");
        NativeSequence sequence;
        if (kind == "recurrence") sequence = read_linear_recurrence(words, offset);
        else if (kind == "formula") sequence = read_formula(words, offset);
        else throw runtime_error("unknown kind " + kind);
        sequence.id = stoi(id.substr(1));
        sequence.offset = offset;
        sequence.from_oeis = true;
        return sequence;
    }
    catch (const exception &error) {
        throw runtime_error("bad line in a table: " + line.substr(0, 80) + ": " + error.what());
    }
}
