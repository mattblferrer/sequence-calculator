#include "native/search_parts.hpp"

#include <sstream>

string without_spaces_around(const string &text) {
    const size_t from = text.find_first_not_of(' '), to = text.find_last_not_of(' ');
    return from == string::npos ? "" : text.substr(from, to - from + 1);
}

ll read_ll(const string &text) {
    size_t used = 0;
    const ll value = stoll(text, &used);
    if (used != text.size()) throw runtime_error(text + " isn't a number");
    return value;
}

int read_a_number(const string &name) {
    if (name.size() != 7 || name[0] != 'A') throw runtime_error("terms needs an A-number");
    return (int)read_ll(name.substr(1));
}

vector<ll> SearchPart::numbers(size_t least, size_t most) const {
    istringstream words(text);
    vector<ll> found;
    for (string word; words >> word;) found.push_back(read_ll(word));
    if (found.size() < least || found.size() > most) throw runtime_error("wrong number of values after " + name);
    return found;
}

vector<SearchPart> read_search(const string &line) {
    vector<SearchPart> parts;
    istringstream items(line);
    for (string item; getline(items, item, ';');) {
        item = without_spaces_around(item);
        const size_t space = item.find(' ');
        parts.push_back({item.substr(0, space), space == string::npos ? "" : without_spaces_around(item.substr(space))});
    }
    if (parts.empty()) throw runtime_error("the search is missing");
    return parts;
}

bool PrimeTests::prime(const Num &value, const Num &hint) {
    const Primality found = primality(value, limits);
    if (found == Primality::Probable && !unproven) waiting.push_back({value, hint.is_small() ? hint.small() : 0});
    return found != Primality::Composite;
}

bool PrimeTests::composite(const Num &value) {
    return value > Num(1) && (unproven ? primality(value, limits) == Primality::Composite : !is_certainly_prime(value, limits));
}

bool PrimeTests::proven() {
    sort(waiting.begin(), waiting.end());
    const bool all = all_of(waiting.begin(), waiting.end(), [&](const auto &entry) {
        return prove_prime(entry.first.to_big(), limits, entry.second);
    });
    waiting.clear();
    return all;
}

vector<char> wanted_residues(const vector<ll> &numbers) {
    const ll m = numbers.at(0);
    if (m < 1 || m > 100000000) throw runtime_error("the modulus is too small or too large");
    vector<char> wanted((size_t)m);
    for (size_t i = 1; i < numbers.size(); i++) wanted[(size_t)positive_rest(numbers[i], m)] = 1;
    return wanted;
}
