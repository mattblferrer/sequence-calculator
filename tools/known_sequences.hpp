#pragma once

// All sequences that are native so far, in C++ or in DIR/tables, for programs that look for formulas with other sequences.

#include <filesystem>
#include <fstream>
#include <sstream>

#include "engine/engine.hpp"
#include "native/native.hpp"
#include "num/a_number.hpp"

class Known {
public:
    explicit Known(const string &folder) {
        const filesystem::path tables = filesystem::path(folder) / "tables";
        for (const auto &file : filesystem::directory_iterator(tables)) {
            ostringstream text;
            text << ifstream(file.path(), ios::binary).rdbuf();
            engine.add_file("tables/" + file.path().filename().string(), text.str());
        }
    }

    // The functions that it gives only work for as long as this exists
    FindSequence find() const {
        return [this](int id) { return engine.sequence(id); };
    }

    NativeSequence transform(const string &text, ll offset, const vector<Num> &first = {}) const {
        return checked(transform_sequence(text, offset, first, find()));
    }
    NativeSequence triangle(const string &layout, const string &formula, ll offset, const vector<Num> &first) const {
        return checked(triangle_sequence(layout, formula, offset, first, find()));
    }

    vector<int> available() const { return engine.available(); }

private:
    // Everything that this sequence needs has to be there too. So one can't need itself, because it isn't in a table yet.
    NativeSequence checked(NativeSequence sequence) const {
        for (int source : sequence.sources) {
            if (!engine.sequence(source)) throw runtime_error(NOT_NATIVE + a_number(source));
            for (const NativeSequence *needed : engine.calculated_from(source))
                for (int other : needed->sources)
                    if (!engine.sequence(other)) throw runtime_error(NOT_NATIVE + a_number(other));
        }
        return sequence;
    }

    inline static const string NOT_NATIVE = "needs ";  // transforms.py looks for this
    Engine engine;
};
