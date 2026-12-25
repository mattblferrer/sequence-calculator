// The functions the web page can call, as methods of a JavaScript object. Everything crosses over as strings, numbers
// of a harmless size (ms, counts), and plain objects made of those.

#include <emscripten.h>
#include <emscripten/bind.h>

#include "engine/engine.hpp"

using emscripten::val;

static Engine engine;
static unique_ptr<Calculation> calculation;
static Range range;
static Num next_n;

static val problem(const string &failure, const string &detail) {
    val result = val::object();
    result.set("failure", failure);
    result.set("detail", detail);
    return result;
}

static val missing_files(int id) { return val::array(engine.missing_files(id)); }

static void add_file(const string &path, const string &text) { engine.add_file(path, text); }

// "A000045" -> 45, or 0 if it isn't an A-number
static int read_id(const string &text) {
    try {
        return parse_a_number(text);
    }
    catch (const runtime_error &) {
        return 0;
    }
}

// facts about a sequence, once its files are there
static val describe(int id) {
    val result = val::object();
    result.set("aNumber", a_number(id));
    const Published *published = engine.published(id);
    result.set("name", published ? published->name : "");
    const NativeSequence *native = find_native(id);
    result.set("known", native != nullptr);
    result.set("firstN", native ? std::to_string(native->offset) : "");
    result.set("method", string(native ? native->method : ""));
    return result;
}

// Begins a calculation. Returns {single} or a problem. Then call next_term() until it returns null.
static val start(int id, const string &n, double seconds, double max_digits) {
    calculation.reset();
    try {
        range = parse_range(n);
    }
    catch (const runtime_error &error) {
        return problem("Input", error.what());
    }
    next_n = range.from;
    calculation = make_unique<Calculation>(engine, id, Limits(emscripten_get_now, seconds * 1000, (ll)max_digits));
    val result = val::object();
    result.set("single", range.single);
    return result;
}

static val next_term() {
    if (!calculation || next_n > range.to) return val::null();
    Num n = next_n;
    next_n = next_n + 1;
    Outcome outcome = calculation->term(n);
    val result;
    if (auto *stopped = get_if<Problem>(&outcome)) {
        result = problem(name_of(stopped->kind), stopped->detail);
        result.set("raisingHelps", stopped->raising_helps);
        calculation.reset();  // the terms after it wouldn't do better
    }
    else {
        const Answer &answer = get<Answer>(outcome);
        result = val::object();
        result.set("value", answer.value.to_string());
        result.set("digits", (double)answer.value.digits());
        result.set("trust", string(name_of(answer.trust)));
        result.set("explanation", answer.explanation);
        result.set("disagrees", answer.disagrees);
        result.set("ms", answer.ms);
    }
    result.set("n", n.to_string());
    return result;
}

static int sequence_count() { return (int)native_sequences().size(); }

EMSCRIPTEN_BINDINGS(sequence_calculator) {
    emscripten::function("sequenceCount", &sequence_count);
    emscripten::function("missingFiles", &missing_files);
    emscripten::function("addFile", &add_file);
    emscripten::function("readId", &read_id);
    emscripten::function("describe", &describe);
    emscripten::function("start", &start);
    emscripten::function("nextTerm", &next_term);
}
