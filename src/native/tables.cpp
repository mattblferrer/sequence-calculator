// The files in web/data/tables: one row for each sequence that a general algorithm computes from a few parameters.
//
//     sequence,offset,kind,status,coefficients,first_terms,formula
//     A000073,0,recurrence,proven,1 1 1,0 0 1,
//     A006172,0,formula,,,,1+F(2*n+1)+(-1)^n*L(n)
//     A048250,1,multiplicative,,,,p+1
//     A009006,0,series,,1 1 0 1000,,1+tan(x)
//     A019609,1,constant,,,,pi*e
//     A002485,0,fraction,,numerators -2,,pi
//     A248860,0,automaton,,2d 483 on,,
//     A001463,1,transform,,1000000,,sums(A001462)
//     A000353,1,prime,,,,primes; mod 40 7 19 23; prime (p-1)/2
//     A001494,1,number,,,,numbers 1; if A000010(k)=A000010(k+2)
//     A008277,1,triangle,,rows 1 1 n 2001000,1,k*T(n-1,k)+T(n-1,k-1)
//     A001300,0,partition,,1000000,,"parts=1,5,10,25,50"
//     A005566,0,walk,,1000,,"steps=1,0 -1,0 0,1 0,-1;region=x>=0 y>=0"
//     A297815,1,grid,,210,,"rows=n;columns=n;values=0..1;first=least;each=count(king:y=x) in 1,2"
//     A102677,0,list,,1000000,,"count(x->x>6,digits(n,10))"
//     A002373,3,value,,,,least prime k >= 3; prime 2*n-k
//
// Which columns are used depends on the kind. A multiplicative function has the status derived if its formula isn't in the
// OEIS. A formula with commas is in quotation marks.

#include <sstream>

#include "native/native.hpp"

vector<Num> read_numbers(const string &text) {
    vector<Num> numbers;
    istringstream items(text);
    for (string item; getline(items, item, ' ');) numbers.push_back(Num(item));
    return numbers;
}

static vector<string> split_row(const string &line) {
    vector<string> fields(1);
    bool quoted = false;
    for (char c : line) {
        if (c == '"') quoted = !quoted;
        else if (c == ',' && !quoted) fields.emplace_back();
        else fields.back() += c;
    }
    if (quoted) throw runtime_error("a quotation mark is missing");
    return fields;
}

static ll read_offset(const string &text) {
    size_t used = 0;
    ll offset = text.empty() ? 0 : stoll(text, &used);
    if (text.empty() || used != text.size()) throw runtime_error("the offset isn't a number");
    return offset;
}

NativeSequence read_table_row(const string &line, const FindSequence &find) {
    try {
        vector<string> fields = split_row(line);
        if (fields.size() != 7) throw runtime_error("it doesn't have 7 columns");
        if (fields[0].size() != 7) throw runtime_error("it needs an A-number");
        TableRow row{read_offset(fields[1]), fields[3], fields[4], fields[5], fields[6]};
        const string &kind = fields[2];
        NativeSequence sequence;
        if (kind == "recurrence") sequence = read_linear_recurrence(row);
        else if (kind == "formula") sequence = read_formula(row);
        else if (kind == "multiplicative") sequence = read_multiplicative(row);
        else if (kind == "series") sequence = read_generating_function(row);
        else if (kind == "constant") sequence = read_constant(row);
        else if (kind == "fraction") sequence = read_continued_fraction(row);
        else if (kind == "automaton") sequence = read_automaton(row);
        else if (kind == "digit") sequence = read_digit_function(row);
        else if (kind == "list") sequence = read_digit_list(row, find);
        else if (kind == "transform") sequence = read_transform(row, find);
        else if (kind == "prime") sequence = read_prime_search(row, find);
        else if (kind == "number") sequence = read_number_search(row);
        else if (kind == "triangle") sequence = read_triangle(row, find);
        else if (kind == "partition") sequence = read_partition(row, find);
        else if (kind == "walk") sequence = read_walk(row);
        else if (kind == "grid") sequence = read_grid(row);
        else if (kind == "word") sequence = read_word(row, find);
        else if (kind == "value") sequence = read_value_search(row);
        else throw runtime_error("unknown kind " + kind);
        sequence.id = stoi(fields[0].substr(1));
        sequence.offset = row.offset;
        // not if it is our own algorithm, or a formula that we derived, because the OEIS has none
        if (kind == "automaton" || kind == "digit" || kind == "prime" || kind == "number" || kind == "partition" ||
            kind == "value" || kind == "walk" || kind == "grid" || kind == "word" || kind == "list")
            sequence.from_oeis = false;
        else if (kind != "transform") sequence.from_oeis = row.status != "derived";  // read_transform sets it itself
        return sequence;
    }
    catch (const exception &error) {
        throw runtime_error("bad row in a table: " + line.substr(0, 80) + ": " + error.what());
    }
}
