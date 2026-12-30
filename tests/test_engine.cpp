// The engine: labels, every failure reason, and which data files it asks for.

#include "check.hpp"
#include "engine/engine.hpp"

static double fake_time = 0;

static void add_files(Engine &engine) {
    engine.add_file("terms/000.txt",
                    "A000045 0 0,1,1,2,4 Fibonacci numbers, with a wrong term at the end.\n"
                    "A000040 1 2,3,5\n"
                    "A000126 1 1,2,4,8,15,27\n");
    engine.add_file("tables/000.csv", TABLE_COLUMNS + "\nA000079,0,recurrence,proven,2,1,\n"
                                          "A000126,1,recurrence,unproven,3 -2 -1 1,1 2 4 8,\n"
                                          "A004830,1,recurrence,proven,2 -1,0 1 2 4 5,\n");
}

static const Engine &sample() {
    static Engine engine;
    static const bool filled = (add_files(engine), true);
    CHECK(filled);
    return engine;
}

static string ask(int id, const Num &n) {
    fake_time = 0;
    // a clock that moves 1 ms each time someone looks at it
    Outcome outcome = Calculation(sample(), id, Limits([] { return fake_time++; }, 100, 1000)).term(n);
    if (auto *problem = get_if<Problem>(&outcome))
        return string(name_of(problem->kind)) + (problem->raising_helps ? ", raise the limit" : "");
    Answer &answer = get<Answer>(outcome);
    return answer.value.to_string() + " " + name_of(answer.trust) + (answer.disagrees ? " disagrees" : "");
}

static void test_labels() {
    CHECK_EQUAL(ask(45, 0), "0 Published");
    CHECK_EQUAL(ask(45, 3), "2 Published");
    CHECK_EQUAL(ask(45, 4), "4 Published disagrees");  // the published term, not the computed 3
    CHECK_EQUAL(ask(45, 5), "5 Native");
    CHECK_EQUAL(ask(40, 1), "2 Published");  // starts at 1
    CHECK_EQUAL(ask(40, 3), "5 Published");
    CHECK_EQUAL(ask(40, 4), "7 Native");
    CHECK_EQUAL(ask(10, 9), "6 Native");  // no published terms at all
    CHECK_EQUAL(ask(79, 10), "1024 Native");  // from a table, and proven
    CHECK_EQUAL(ask(4830, 5), "5 Published");  // given in the table, though the engine has no published terms of it
    CHECK_EQUAL(ask(4830, 6), "6 Native");
    CHECK_EQUAL(ask(126, 6), "27 Published");
    CHECK_EQUAL(ask(126, 7), "47 Unproven");
}

static void test_failures() {
    CHECK_EQUAL(ask(40, 0), "BelowOffset");
    CHECK_EQUAL(ask(45, -1), "BelowOffset");
    CHECK_EQUAL(ask(1, 5), "NotAvailable");
    CHECK_EQUAL(ask(142, 1000), "TooLarge, raise the limit");
    CHECK_EQUAL(ask(110, 1000000), "TooLarge");  // above the largest n, whatever the limits
    CHECK_EQUAL(ask(720, 10000000000000LL), "Time, raise the limit");
}

static void test_files() {
    Engine engine;
    CHECK(engine.missing_files(1) == vector<string>{"tables/000.csv"});  // it may be in the table
    engine.add_file("tables/000.csv", TABLE_COLUMNS + "\nA000079,0,recurrence,proven,2,1,\n");
    CHECK(engine.missing_files(1).empty());  // it isn't, so its terms aren't needed
    CHECK(engine.missing_files(79) == vector<string>{"terms/000.txt"});
    CHECK(engine.sequence(79) && engine.sequence(45) && !engine.sequence(1));
    CHECK_EQUAL(engine.available().size(), native_sequences().size() + 1);
    vector<string> missing = engine.missing_files(281959);
    CHECK(missing.size() == 1 && missing[0] == "terms/281.txt");
    engine.add_file(missing[0], "");
    CHECK(engine.missing_files(281959).empty());
    CHECK(engine.missing_files(45)[0] == "terms/000.txt");
    CHECK_EQUAL(sample().published(45)->name, "Fibonacci numbers, with a wrong term at the end.");
    CHECK_EQUAL(sample().published(40)->name, "");
    CHECK(sample().published(1) == nullptr);

    engine.add_file("tables/399.csv", "");  // the page passes this for a file that doesn't exist
    // without the names of the columns, or not all of them
    for (string bad : {"A000079,0,recurrence,proven,2,1,\n", "sequence,offset\n"}) {
        bool refused = false;
        try {
            engine.add_file("tables/001.csv", bad);
        }
        catch (const runtime_error &) {
            refused = true;
        }
        CHECK(refused);
    }

    bool rejected = false;
    try {
        engine.add_file("terms/001.txt", "A001000 zero 1,2");
    }
    catch (const runtime_error &) {
        rejected = true;
    }
    CHECK(rejected);
}

static string explanation(int id, const Num &n) {
    return get<Answer>(Calculation(sample(), id, Limits()).term(n)).explanation;
}

static void test_explanations() {
    CHECK(explanation(45, 0).find("matches it") != string::npos);
    CHECK(explanation(45, 4).find("computed something else") != string::npos);
    CHECK(explanation(45, 9).find("written and tested in this project") != string::npos);
    CHECK(explanation(79, 9).find("the OEIS lists as a fact") != string::npos);
    CHECK(explanation(126, 9).find("as a conjecture") != string::npos);
    CHECK(explanation(126, 4).find("starts from") != string::npos);  // given, not computed
    CHECK(explanation(126, 5).find("matches it") != string::npos);
    CHECK(explanation(126, 9).find("gives 2 published terms correctly") != string::npos);
}

// Sequences that are calculated from others, which can be in another table.
static void test_sources() {
    Engine engine;
    engine.add_file("tables/901.csv", TABLE_COLUMNS + "\nA901000,0,transform,,20,,sums(A902000)\n"
                                                      "A901001,1,transform,,20,,\"convolution(A000040,A903000)\"\n"
                                                      "A901002,0,transform,,20,,sums(A000079)\n"
                                                      "A901003,0,transform,,,,A901001(n+1)+A000126(n+1)\n");
    // first all tables, one after the other as it learns about them, and then the terms
    CHECK(engine.missing_files(901000) == vector<string>{"tables/902.csv"});
    CHECK((engine.missing_files(901003) == vector<string>{"tables/000.csv", "tables/903.csv"}));
    engine.add_file("tables/902.csv", TABLE_COLUMNS + "\nA902000,0,transform,,20,,\"every(A903000,2,0)\"\n");
    CHECK(engine.missing_files(901000) == vector<string>{"tables/903.csv"});
    engine.add_file("tables/903.csv", TABLE_COLUMNS + "\nA903000,0,recurrence,unproven,2,1,\n");
    CHECK(engine.missing_files(901000) == vector<string>{"terms/901.txt"});
    engine.add_file("terms/901.txt", "A901000 0 1,5,21\n");
    CHECK(engine.missing_files(901000).empty());
    add_files(engine);
    CHECK_EQUAL(engine.calculated_from(901003).size(), 5);  // with A000126, and with A901001, A000040 and A903000
    CHECK_EQUAL(engine.calculated_from(40).size(), 1);

    const auto answer = [&](int id, const Num &n) { return get<Answer>(Calculation(engine, id, Limits()).term(n)); };
    CHECK_EQUAL(answer(901000, 3).value.to_string(), "85");  // 1 + 4 + 16 + 64
    // it is only as proven as the sequences that it comes from
    CHECK(answer(901000, 3).trust == Trust::Unproven && answer(901001, 5).trust == Trust::Unproven);
    CHECK(answer(901000, 2).trust == Trust::Published && !answer(901000, 2).disagrees);
    CHECK(answer(901000, 3).explanation.find("calculated from another sequence, for which") != string::npos);
    CHECK(answer(901002, 5).trust == Trust::Native && answer(901002, 5).explanation.find("lists as a fact") != string::npos);
    // A901001(2) = 2 2^1 + 3 2^0, and A000126(2) = 2
    CHECK_EQUAL(answer(901003, 1).value.to_string(), "9");

    // a circle, and one sequence that doesn't exist
    engine.add_file("tables/904.csv", TABLE_COLUMNS + "\nA904000,0,transform,,20,,sums(A904001)\n"
                                                      "A904001,0,transform,,,,A904002(n)+1\n"
                                                      "A904002,0,transform,,,,A904000(n+1)-1\n"
                                                      "A904003,0,transform,,20,,sums(A904999)\n");
    bool refused = false;
    try {
        engine.missing_files(904000);
    }
    catch (const runtime_error &error) {
        refused = string(error.what()).find("calculated from itself") != string::npos;
    }
    CHECK(refused);
    const Outcome outcome = Calculation(engine, 904003, Limits()).term(3);
    CHECK(get<Problem>(outcome).kind == Failure::Internal);
}

// A range of a sequence that computes all its terms at once gives the same as one term at a time.
static void test_ranges() {
    const Engine &engine = sample();
    for (int id : {40, 41, 81, 959, 796, 521, 1248}) {
        const ll first = find_native(id)->offset;
        Calculation range(engine, id, Limits());
        for (ll n = first; n < first + 120; n++) {
            const Num alone = get<Answer>(Calculation(engine, id, Limits()).term(n)).value;
            CHECK_EQUAL(get<Answer>(range.term(n)).value.to_string(), alone.to_string());
        }
        CHECK(get<Answer>(range.term(first + 5)).value == get<Answer>(Calculation(engine, id, Limits()).term(first + 5)).value);
    }
    // far away, it doesn't list all the terms before: that took gigabytes for these
    for (int id : {40, 1248}) {
        Calculation primes(engine, id, Limits());
        CHECK(get<Answer>(primes.term(100000000)).value == (id == 40 ? Num(2038074743) : Num(2038074743) * 2038074743));
        CHECK(get<Answer>(primes.term(100000001)).value == (id == 40 ? Num(2038074751) : Num(2038074751) * 2038074751));
    }
    // near a limit it only computes what was asked for: the number of partitions of 1000 has 32 digits
    Calculation partitions(engine, 41, Limits(nullptr, 0, 32));
    CHECK(holds_alternative<Answer>(partitions.term(999)) && holds_alternative<Answer>(partitions.term(1000)));
    CHECK_EQUAL(get<Problem>(partitions.term(2000)).kind == Failure::TooLarge, true);
    Calculation largest(engine, 273, Limits());
    CHECK(holds_alternative<Answer>(largest.term(0)) && holds_alternative<Answer>(largest.term(20)));
    CHECK(get<Problem>(largest.term(86)).kind == Failure::TooLarge);
}

static string input_error(const string &text) {
    try {
        parse_range(text);
        return "";
    }
    catch (const runtime_error &error) {
        return error.what();
    }
}

static void test_input() {
    CHECK_EQUAL(parse_a_number("A000045"), 45);
    CHECK_EQUAL(parse_a_number("a45"), 45);
    CHECK(parse_range("7").single && parse_range(" 7 ").from == Num(7));
    CHECK(!parse_range("-2..5").single && parse_range("-2 .. 5").from == Num(-2) && parse_range("-2..5").to == Num(5));
    CHECK(parse_range("1" + string(30, '0')).from.digits() == 31);
    CHECK(input_error("").find("missing") != string::npos);
    CHECK(input_error("0..").find("missing") != string::npos);
    CHECK(input_error("1.5").find("not a whole number") != string::npos);
    CHECK(input_error("5..2").find("ends before") != string::npos);
    CHECK(input_error("0..10000").find("at most 10000") != string::npos);
}

int main() {
    test_labels();
    test_failures();
    test_files();
    test_explanations();
    test_sources();
    test_ranges();
    test_input();
    return test_result();
}
