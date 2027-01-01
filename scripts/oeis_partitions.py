"""Turns names in the OEIS such as "Number of partitions of n into distinct odd primes" into rules for partitions, in the
language of src/native/part_rules.hpp. Used by partition_rules.py.

rules(name) gives the rules to try, the most likely one first, or [] if something in the name can't be read. Everything in
the name has to be read: a word that is left over could be a condition. Only comments such as "; see A000041" are cut off.
"""

import re
from math import lcm

NUMBERS = {word: i for i, word in enumerate("zero one two three four five six seven eight nine ten eleven twelve".split())}
ORDINALS = {"fourth": 4, "fifth": 5, "sixth": 6, "seventh": 7, "eighth": 8, "ninth": 9, "tenth": 10}
NUMBER = r"(?:\d+|" + "|".join(NUMBERS) + ")"

OMEGA, BIG_OMEGA, MU, TAU = "A001221(k)", "A001222(k)", "A008683(k)", "A000005(k)"

# Kinds of numbers as sets of parts. The first that fits at the start of the text counts, so longer names go first
NOUNS = [(re.compile(pattern), parts) for pattern, parts in [
    (r"sums of exactly (\w+) distinct powers of 2", "if A000120(k)={0}"),
    (r"odd primes?( numbers)?", "primes where k>2"),
    (r"(?:prime (?:numbers|parts|summands)|primes(?: parts)?|noncomposite parts > 1)", "primes"),
    (r"(\d+) ?\*? ?k ?\+ ?(\d+) primes", "primes where k%{0}={1}"),
    (r"(\d+)k-1 primes", "primes where (k+1)%{0}=0"),
    (r"Chen primes", "primes where A001222(k+2)<=2"),
    (r"nonsquares|nonsquare (?:numbers|parts)", "not k^2"),
    (r"non-?triangular (?:numbers|parts)", "not values 1 k*(k+1)/2"),
    (r"positive cubes", "k^3"),
    (r"(?:squares|squares and cubes|parts that are squares) or cubes", "k^2 or k^3"),
    (r"odd squarefree parts", f"if (k%2=1)*({MU}<>0)"),
    (r"parts that are not squarefree", f"if {MU}=0"),
    (r"odd squares", "k^2 where k%2=1"),
    (r"odd cubes", "k^3 where k%2=1"),
    (r"odd triangular numbers", "values 1 k*(k+1)/2 where k%2=1"),
    (r"even triangular numbers", "values 1 k*(k+1)/2 where k%2=0"),
    (r"odd Fibonacci (?:numbers|parts)", "A000045 where k%2=1"),
    (r"even Fibonacci (?:numbers|parts)", "A000045 where k%2=0"),
    (r"odd prime parts", "primes where k>2"),
    (r"(?:products of 4 primes|4-almost primes)", f"if {BIG_OMEGA}=4"),
    (r"products of (\d) primes", f"if {BIG_OMEGA}={{0}}"),
    (r"squares of positive integers", "k^2"),
    (r"numbers of the form 2\^j-1, ?j=1,2,\.+|parts of the form 2\^j-1, ?j=1,2,\.+|powers of two minus one", "values 1 2^k-1"),
    (r"positive numbers one less than a square", "values 2 k^2-1"),
    (r"products of at least two consecutive positive integers", "A045619"),
    (r"lucky parts", "A000959"),
    (r"palindrome parts in base 2", "A006995"),
    (r"n-th powers", "values 1 k^n"),
    (r"aliquant parts", "all where n%k<>0"),
    (r"(?:nonprime|noncomposite) squarefree (?:numbers|parts)", f"if (1-isprime(k))*({MU}<>0)"),
    (r"squarefree semiprimes?(?: parts| numbers)?", f"if ({BIG_OMEGA}=2)*({OMEGA}=2)"),
    (r"squarefree numbers that are not prime", f"if (1-isprime(k))*({MU}<>0)"),
    (r"squarefree (?:numbers|parts|integers)", f"if {MU}<>0"),
    (r"non-?squarefree (?:numbers|parts)", f"if {MU}=0"),
    (r"(?:odd prime powers|powers of odd primes)", f"if (k%2=1)*({OMEGA}=1)"),
    (r"prime powers?(?: parts| numbers)?", f"if {OMEGA}=1"),
    (r"(?:parts that are powers of primes|powers of primes)", f"if {OMEGA}=1"),
    (r"non-?prime powers?(?: parts| numbers)?", f"if {OMEGA}<>1"),
    (r"(?:semiprimes?|biprimes?)(?: parts| numbers)?", f"if {BIG_OMEGA}=2"),
    (r"(?:products of 3 primes|3-almost primes)", f"if {BIG_OMEGA}=3"),
    (r"products of two distinct primes", f"if ({BIG_OMEGA}=2)*({OMEGA}=2)"),
    (r"non-?primes?(?: parts| numbers)?", "not primes"),
    (r"composites?(?: parts| numbers)?", "if (k>1)*(1-isprime(k))"),
    (r"squares of primes", "values 1 A000040(k)^2"),
    (r"cubes of primes", "values 1 A000040(k)^3"),
    (r"primes (?:and|or) squares of primes|parts that are primes or squares of primes", "primes or values 1 A000040(k)^2"),
    (r"primorials?(?: numbers)?", "A002110"),
    (r"perfect powers?(?: parts)?", "A001597"),
    (r"perfect numbers", "A000396"),
    (r"powerful (?:numbers|parts)", "A001694"),
    (r"squares?(?: parts| numbers)?", "k^2"),
    (r"cubes?(?: parts| numbers)?", "k^3"),
    (r"(\d+)(?:th|st|nd|rd)[ -]powers", "k^{0}"),
    (r"(fourth|fifth|sixth|seventh|eighth|ninth|tenth)[ -]powers", "k^{0}"),
    (r"(?:centered )triangular numbers", "values 1 (3*k^2-3*k+2)/2"),
    (r"centered square numbers", "values 1 2*k*(k-1)+1"),
    (r"centered pentagonal numbers", "values 1 (5*k^2-5*k+2)/2"),
    (r"centered hexagonal numbers", "values 1 3*k*(k-1)+1"),
    (r"triangular (?:numbers|parts)", "values 1 k*(k+1)/2"),
    (r"(?:nonzero |positive )?tetrahedral (?:numbers|parts)", "values 1 k*(k+1)*(k+2)/6"),
    (r"(?:nonzero )?square pyramidal numbers", "values 1 k*(k+1)*(2*k+1)/6"),
    (r"(?:nonzero )?pentagonal pyramidal numbers", "values 1 k^2*(k+1)/2"),
    (r"(?:nonzero )?hexagonal pyramidal numbers", "values 1 k*(k+1)*(4*k-1)/6"),
    (r"(?:nonzero )?octahedral numbers", "values 1 k*(2*k^2+1)/3"),
    (r"(?:nonzero )?dodecahedral numbers", "values 1 k*(3*k-1)*(3*k-2)/2"),
    (r"(?:nonzero )?icosahedral numbers", "values 1 k*(5*k^2-5*k+2)/2"),
    (r"generalized pentagonal (?:numbers|parts)", "A001318"),
    (r"generalized heptagonal numbers", "A085787"),
    (r"generalized octagonal numbers", "A001082"),
    (r"(?:nonzero )?pentagonal (?:numbers|parts)", "values 1 k*(3*k-1)/2"),
    (r"(?:nonzero )?hexagonal (?:numbers|parts)", "values 1 k*(2*k-1)"),
    (r"(?:nonzero )?heptagonal (?:numbers|parts)", "values 1 k*(5*k-3)/2"),
    (r"(?:nonzero )?octagonal (?:numbers|parts)", "values 1 k*(3*k-2)"),
    (r"(?:oblong|pronic|promic) (?:numbers|parts)", "values 1 k*(k+1)"),
    (r"repunits?(?: numbers)?", "values 1 (10^k-1)/9"),
    (r"(?:decimal )?repdigits?(?: numbers)?", "A010785"),
    (r"(?:decimal )?palindromic primes", "A002385"),
    (r"(?:decimal )?palindrom(?:es|ic parts|ic numbers)", "A002113"),
    (r"(?:parts that are )?powers of 2 (?:or|and) (?:of )?3", "2^k or 3^k"),
    (r"(?:parts that are )?powers of (two|three|four|five|six|seven|eight|nine|ten|\d+)", "{0}^k"),
    (r"powers of n", "n^k"),
    (r"powers of two minus one|Mersenne numbers|numbers of the form 2\^k ?- ?1", "values 1 2^k-1"),
    (r"(?:positive |nonzero )?Fibonacci (?:numbers|parts)", "A000045"),
    (r"Lucas (?:numbers|parts)", "A000032"),
    (r"(?:nonzero )?Pell (?:numbers|parts)", "A000129"),
    (r"(?:nonzero |positive )?Jacobsthal (?:numbers|parts)", "A001045"),
    (r"Catalan (?:numbers|parts)", "A000108"),
    (r"Motzkin (?:numbers|parts)", "A001006"),
    (r"Bell numbers", "A000110"),
    (r"partition numbers", "A000041"),
    (r"(?:parts that are )?factorials?(?: parts| numbers)?", "values 1 k!"),
    (r"central binomial coefficients", "A001405"),
    (r"central polygonal numbers", "values 1 k*(k+1)/2+1"),
    (r"Ulam numbers", "A002858"),
    (r"lucky numbers", "A000959"),
    (r"ludic numbers", "A003309"),
    (r"happy numbers", "A007770"),
    (r"practical numbers", "A005153"),
    (r"abundant numbers", "if A000203(k)>2*k"),
    (r"deficient numbers", "if A000203(k)<2*k"),
    (r"evil (?:numbers|parts)", "if A000120(k)%2=0"),
    (r"odious (?:numbers|parts)", "if A000120(k)%2=1"),
    (r"brilliant numbers", "A078972"),
    (r"refactorable (?:numbers|parts)", f"if k%{TAU}=0"),
    (r"lesser of twin primes", "if isprime(k)*isprime(k+2)"),
    (r"greater of twin primes", "if isprime(k)*isprime(k-2)"),
    (r"twin primes", "if isprime(k)*(isprime(k-2)+isprime(k+2))"),
    (r"Sophie Germain primes", "if isprime(k)*isprime(2*k+1)"),
    (r"3-smooth (?:numbers|parts)", "A003586"),
    (r"5-smooth (?:numbers|parts)", "A051037"),
    (r"7-smooth (?:numbers|parts)", "A002473"),
    (r"(?:positive )?odd (?:numbers|parts|integers|positive integers)", "1 mod 2"),
    (r"(?:positive )?even (?:numbers|parts|integers|positive integers)", "0 mod 2"),
    (r"proper divisors of n", "divisors where k<n"),
    (r"nonprime divisors of n", "divisors where 1-isprime(k)"),
    (r"squarefree divisors of n", f"divisors where {MU}<>0"),
    (r"unitary divisors of n", "divisors where gcd(k,n/k)=1"),
    (r"prime divisors of n|primes dividing n", "divisors where isprime(k)"),
    (r"prime power divisors of n", f"divisors where {OMEGA}=1"),
    (r"divisors of n", "divisors"),
    (r"divisors > 1 of n", "divisors where k>1"),
    (r"decreasing |consecutive ", None),
    (r"(?:positive |nonzero )?(?:parts|integers|numbers|terms|summands)", "all"),
]]

# What can follow a kind of numbers. {0} is a number of it
CONDITIONS = [(re.compile(pattern), formula) for pattern, formula in [
    (r"(?:from |in )?(?:the set )?\[ ?1 ?, ?(\d+) ?\]?", "k<={0}"),
    (r"(?:of |taken from )\{1, ?\.+, ?(\d+)\}?", "k<={0}"),
    (r"no larger than n/2|not greater than n/2|(?:<=|at most) n/2", "2*k<=n"),
    (r"(?:not greater than|not exceeding|<=|at most|no larger than|less than or equal to) (?:sqrt\(n|the square root of n)\)?", "k^2<=n"),
    (r"(?:not less than|>=|at least|greater than or equal to) (?:sqrt\(n|the square root of n)\)?", "k^2>=n"),
    (r"(?:not greater than|not exceeding|<=|at most) (?:floor\()?log_2\(n\)*", "2^k<=n"),
    (r"(?:not greater than|not exceeding|<=|at most|not larger than) (?:phi\(n|the Euler totient of n)\)?(?:, where phi is Euler's totient function(?: \(A000010\))?)?", "k<=A000010(max(n,1))"),
    (r"(?:not greater than|not exceeding|<=|at most) (?:tau\(n|the number of divisors of n)\)?", "k<=A000005(max(n,1))"),
    (r"(?:>=|not less than) n\b", "k>=n"),
    (r"(?:with |having )?no part (?:larger|greater) than (\d+)", "k<={0}"),
    (r"(?:with |having )?no part (?:larger|greater) than n/2", "2*k<=n"),
    (r"prime to (\d+)", "gcd(k,{0})=1"),
    (r"prime to (\d+), (\d+) and (\d+)", "gcd(k,{0}*{1}*{2})=1"),
    (r"that are not factors of n|that do not divide n|which do not divide n", "n%k<>0"),
    (r"free of hexagonal numbers", "1-issquare(8*k+1)*(k%2)"),
    (r"(?:divisible by|multiples of) (\d+), ?(\d+),? or (\d+)", "(k%{0}=0)+(k%{1}=0)+(k%{2}=0)"),
    (r"with an odd number of prime (?:divisors|factors) that are all distinct", "A008683(k)=-1"),
    (r"(?:each )?(?:>=|at least|not less than|not smaller than|greater than or equal to) ?(\d+)", "k>={0}"),
    (r"(?:each |all )?(?:>|greater than|larger than|that are greater than|exceeding) ?(\d+|one)", "k>{0}"),
    (r"(?:each )?(?:<=|at most|not greater than|not exceeding|less than or equal to|that are at most|not larger than|up to) ?(\d+)", "k<={0}"),
    (r"(?:each )?(?:<|less than|smaller than) ?(\d+)", "k<{0}"),
    (r"(?:each )?(?:<=|at most|not greater than|not exceeding|less than or equal to|that are at most|not larger than|no larger than) ?n\b", "k<=n"),
    (r"(?:each )?(?:<|less than|smaller than) ?n\b", "k<n"),
    (r"(?:each )?(?:>|greater than) ?n\b", "k>n"),
    (r"(?:other than|except|not equal to|unequal to) (\d+)", "k<>{0}"),
    (r"(?:that do not|not|that don't) divid(?:e|ing) n\b", "n%k<>0"),
    (r"(?:that divide|dividing) n\b", "n%k=0"),
    (r"(?:that are |which are )?(?:all )?(?:coprime|relatively prime|prime) to n\b", "gcd(k,n)=1"),
    (r"(?:that are |which are )?(?:coprime|relatively prime|prime) to (\d+)", "gcd(k,{0})=1"),
    (r"(?:that are )?(?:not coprime|not relatively prime|noncoprime) to n\b", "gcd(k,n)>1"),
    (r"(?:that are )?not divisible by (\d+)", "k%{0}<>0"),
    (r"(?:that are )?not multiples of (\d+)", "k%{0}<>0"),
    (r"(?:that are )?divisible by (\d+) or (\d+)", "(k%{0}=0)+(k%{1}=0)"),
    (r"(?:that are )?(?:divisible by|multiples of) (\d+)", "k%{0}=0"),
    (r"with digital root ?= ?(\d)", "(k-1)%9+1={0}"),
    (r"with an odd number of distinct prime (?:divisors|factors)", f"{OMEGA}%2=1"),
    (r"with an even number of distinct prime (?:divisors|factors)", f"{OMEGA}%2=0"),
    (r"with an odd number of prime (?:divisors|factors)(?: \(counted with multiplicity\))?", f"{BIG_OMEGA}%2=1"),
    (r"with an even number of prime (?:divisors|factors)(?: \(counted with multiplicity\))?", f"{BIG_OMEGA}%2=0"),
    (r"having the same number of distinct prime divisors as n", "A001221(k)=A001221(n)"),
    (r"having the same number of prime divisors \(counted with multiplicity\) as n", "A001222(k)=A001222(n)"),
    (r"having the same number of divisors as n", "A000005(k)=A000005(n)"),
]]

COUNTS = {"prime": "isprime(j)", "nonprime": "1-isprime(j)", "composite": "(j>1)*(1-isprime(j))", "square": "issquare(j)",
          "squarefree": "A008683(j)<>0", "triangular": "issquare(8*j+1)", "Fibonacci": "issquare(5*j^2+4)+issquare(5*j^2-4)>0"}

# What is partitioned, as a formula in n
WHOLES = [(re.compile(pattern), formula) for pattern, formula in [
    (r"(?:the integer |the number )?n", ""),
    (r"(\d+) ?\*? ?n", "{0}*n"),
    (r"(\d+) ?\*? ?n ?([-+]) ?(\d+)", "{0}*n{1}{2}"),
    (r"n ?([-+]) ?(\d+)", "n{0}{1}"),
    (r"n\^(\d+)", "n^{0}"),
    (r"(\d+) ?\*? ?n\^(\d+)", "{0}*n^{1}"),
    (r"(\d+)\^n", "{0}^n"),
    (r"(\d+)\^n ?([-+]) ?(\d+)", "{0}^n{1}{2}"),
    (r"(\d+) ?\* ?(\d+)\^n", "{0}*{1}^n"),
    (r"n\^n", "n^n"),
    (r"n!|the factorial of n", "n!"),
    (r"(\d+) ?\*? ?n!", "{0}*n!"),
    (r"n ?\* ?\(n ?\+ ?1\)/2|the n-th triangular number", "n*(n+1)/2"),
    (r"prime\(n\)|(?:the )?n-th prime", "A000040(n)"),
    (r"Fibonacci\(n\)|the n-th Fibonacci number|F\(n\)", "A000045(n)"),
    (r"the n-th Lucas number", "A000032(n)"),
    (r"the n-th Catalan number", "A000108(n)"),
    (r"Bell\(n\)", "A000110(n)"),
    (r"binomial\(2\*?n, ?n\)|the central binomial coefficient binomial\(2n, ?n\)", "A000984(n)"),
    (r"prime\(n\)-1", "A000040(n)-1"),
]]

INDEXED = {"prime": "A000040", "semiprime": "A001358", "composite": "A002808", "Fibonacci": "A000045",
           "partition": "A000041", "decimal palindrome": "A002113", "3-smooth": "A003586", "deficient": "A005100",
           "abundant": "A005101", "3-almost prime": "A014612", "Lucas": "A000032", "Catalan": "A000108", "Bell": "A000110",
           "prime power": "A000961", "squarefree": "A005117"}

START = re.compile(
    r"(?:a\(n\) ?= ?|a\(n\) is )?(?:the |The )?(?:[Nn]umber of )?(?P<strict>strict |distinct )?(?:integer )?"
    r"(?P<order>[Pp]artitions|[Cc]ompositions|(?:ordered )?ways (?:to (?:write|partition|express|represent)|of writing|of partitioning"
    r"|(?:of making|to make) change for)) (?:\(ordered partitions\) )?(?:of )?(?:the integer )?"
    r"(?P<whole>.+?)(?: cents| as)?(?P<rest>,? (?:as|sum|sums|into|in which|in parts|where|with|using|that|having|such that|containing|not|a|an|the) .*)?")


# a condition for the number of some of the parts, and not of all of them
SOME_PARTS = re.compile(rf"(?:with|having) (?:at most|at least|exactly|no more than) (?:{NUMBER}) (?:\w+ )?parts? "
                        r"(?:<|>|=|larger|greater|less|smaller|divisible|congruent|that|which|not)")
# each part is a sum itself
SUMS_AS_PARTS = re.compile(rf"into (?:the )?sums? of (?:exactly )?(?:{NUMBER}) ")
POWERS_OF_2 = re.compile(rf"into sums of exactly (?:{NUMBER}) distinct powers of 2")


def number(text):
    text = text.lower()
    return NUMBERS[text] if text in NUMBERS else int(ORDINALS.get(text, text))


def fill(pattern, match):
    """{0} in the pattern stands for the first group, where words are numbers"""
    values = [value if value is None or value in "+-" else str(number(value)) for value in match.groups()]
    for i, value in enumerate(values):
        pattern = pattern.replace("{%d}" % i, value or "")
    return pattern


def remainders(text):
    """'1,4 mod 5' for '5k+1 or 5k+4', or None"""
    pieces = re.split(r", ?(?:or |and )?| or | and ", text)
    forms = []
    for piece in pieces:
        match = re.fullmatch(r"(?:of (?:the )?forms? )?(\d+) ?\*? ?[knmi](?: ?(\+-|[-+]) ?(\d+))?", piece)
        if not match:
            return None
        rest = int(match[3] or 0)
        forms += [(int(match[1]), sign * rest) for sign in {"-": (-1,), "+-": (1, -1)}.get(match[2], (1,))]
    modulus = lcm(*(m for m, _ in forms))
    found = {r for m, rest in forms for r in range(rest % m, modulus, m)} if modulus <= 1000 else set()
    return f"{','.join(map(str, sorted(found)))} mod {modulus}" if found else None


def congruent(text):
    """The same for '0, 2 or 5 (mod 7)' and '{2, 3, 4} mod 6' and '+-1, +-5 (mod 13)'"""
    match = re.fullmatch(r"\{?((?:\+-)?-?\d+(?:(?:, ?(?:or |and )?| or | and )(?:\+-)?-?\d+)*)\}?,? ?(?:\(mod (\d+)\)|mod(?:ulo)? (\d+))", text)
    if not match:
        return None
    modulus, found = int(match[2] or match[3]), set()
    for piece in re.split(r", ?(?:or |and )?| or | and ", match[1]):
        both = piece.startswith("+-")
        rest = int(piece.removeprefix("+-"))
        found |= {rest % modulus, -rest % modulus} if both else {rest % modulus}
    return f"{','.join(map(str, sorted(found)))} mod {modulus}"


class Reader:
    def __init__(self, text):
        self.text = text
        self.parts, self.where = None, []
        self.options = {}
        self.alternatives = []  # other values for the options, if the words can mean both

    def take(self, pattern):
        """The match of the pattern at the start of what is left, which is then gone; or None"""
        match = re.match(r"(?:" + pattern + r")(?![\w^])", self.text)
        if match:
            self.text = self.text[match.end():].lstrip(" ,")
        return match

    def set(self, key, value):
        """False if there is another value already"""
        return self.options.setdefault(key, value) == value

    def residue_class(self, pattern, read):
        """Takes the longest text that "read" understands, after the pattern"""
        match = re.match(pattern, self.text)
        if not match:
            return None
        rest = self.text[match.end():]
        ends = [found.start() for found in re.finditer(r" |$|[.,;]", rest)]
        for end in reversed(ends):
            if found := read(rest[:end]):
                self.text = rest[end:].lstrip(" ,")
                return found
        return None

    def count(self):
        if match := self.take(rf"(?:exactly |precisely )?(?P<n>{NUMBER}) or more"):
            return self.set("count>", number(match["n"]))
        if match := self.take(rf"(?P<n>{NUMBER}) or fewer"):
            return self.set("count<", number(match["n"]))
        if match := self.take(rf"(?:at least|no fewer than|no less than) (?P<n>{NUMBER})(?! times)"):
            return self.set("count>", number(match["n"]))
        if match := self.take(rf"(?:more than) (?P<n>{NUMBER})(?! times)"):
            return self.set("count>", number(match["n"]) + 1)
        if match := self.take(rf"(?:at most|not more than|no more than|up to) (?P<n>{NUMBER})(?! times| cop)"):
            return self.set("count<", number(match["n"]))
        if match := self.take(rf"(?:exactly |precisely )?(?:a sum of )?(?P<n>{NUMBER})(?! times| kinds| sorts| cop| or )"):
            return self.set("count", number(match["n"]))
        if match := self.take(r"(?:an? )?(even|odd) number of"):
            return self.set("count", match[1])
        if match := self.take(r"(?:parts )?such that (?:the )?number of parts is (even|odd)$"):
            return self.set("count", match[1])
        if match := self.take(r"(?:an? )?(" + "|".join(COUNTS) + ") number of"):
            return self.set("count", COUNTS[match[1]])
        if match := self.take(r"(?:exactly )?n(?= (?:distinct|parts|positive|nonneg|nonzero|prime|square|cube|odd|powers|unordered))"):
            return self.set("count", "j=n")
        if match := self.take(r"at most n(?= (?:distinct|parts|positive|prime|square|cube))"):
            return self.set("count", "j<=n")
        return False

    def noun(self):
        """Reads a set of parts, such as "primes" """
        if self.parts is not None:
            return False
        start = self.text
        lead = r"(?:(?:the )?(?:parts|numbers|integers)(?: that are| which are| each)? )?"
        if found := self.residue_class(r"(?:(?:the )?(?:positive |odd )?(?:parts|numbers|integers|summands) )?(?:each )?(?:that are )?(?:all )?"
                                       r"(?:not (?:congruent|equal) to |not == ?)", congruent):
            self.parts = f"not {found}"
            return True
        if found := self.residue_class(r"(?:(?:the )?(?:parts|numbers|integers|summands) )?(?:each )?(?:that are )?(?:all )?"
                                       r"(?:(?:congruent|equal|equivalent) to |== ?)", congruent):
            self.parts = found
            return True
        if found := self.residue_class(r"(?:in )?(?:parts|numbers) not (?:of (?:the )?forms? )", remainders):
            self.parts = f"not {found}"
            return True
        if found := self.residue_class(r"(?:in )?(?:parts|numbers) (?:of (?:the )?forms? )?", remainders):
            self.parts = found
            return True
        if match := self.take(r"(?:parts |numbers |integers )?(?:from |in )?\[ ?1 ?, ?(\d+) ?\]"):
            self.parts = f"if k<={match[1]}"
            return True
        for prefix in ("", lead):
            for pattern, parts in NOUNS:
                match = self.take(r"(?:parts that are |parts which are |sums of )?" + prefix + pattern.pattern)
                if not match:
                    continue
                if parts is None:
                    self.text = start
                    return False
                self.parts = fill(parts, match)
                if other := self.take(r"(?:\(|, cf\. |cf\. |\[)?(A\d{6})\)?\]?"):
                    self.other = other[1]
                elif other := re.match(r"\((A\d{6})\)", self.text):
                    self.text, self.other = self.text[other.end():].lstrip(" ,"), other[1]
                return True
        return False

    def named_sequence(self):
        """Words that aren't known, but have the number of a sequence after them"""
        if self.parts is not None:
            return False
        match = re.match(r"(?:the |distinct )?[-\w',() ]*?(?:terms of |members of |elements of )?[-\w' ]*?[ (]*(?:cf\. ?|see )?(A\d{6})\)?(?=$|[ .,;])", self.text)
        if not match or re.search(r"\b(?:where|with|such|exactly|least|most|number|no|not|ordered|and|or)\b", self.text[:match.start(1)]):
            return False
        if match[0].startswith("distinct "):
            self.set("each", 1)
        self.parts, self.text = match[1], self.text[match.end():].lstrip(" ,")
        return True

    def modifier(self):
        """Reads something else about the parts"""
        if match := self.take(r"(?:parts )?but with two kinds of parts of sizes 1 to (\d+)|(?:parts )?but with two kinds of parts of sizes ((?:\d+,? ?)+and \d+)"):
            last = int(match[1] or re.findall(r"\d+", match[2])[-1])
            self.parts = self.parts or "all"
            return self.set("kinds", ",".join(["2"] * last + ["1"]))
        if self.take(r"distinct and relatively prime(?: parts)?"):
            self.parts = self.parts or "all"
            return self.set("each", 1) and self.set("gcd", 1)
        if self.take(r"(?:distinct|different|unequal|mutually distinct|pairwise distinct)"):
            return self.set("each", 1)
        if self.take(r"(?:unordered |ordered )?relatively prime parts|parts without a common factor|parts that are relatively prime"):
            self.parts = self.parts or "all"
            return self.set("gcd", 1)
        if self.take(r"parts having a common factor|parts with a common factor"):
            self.parts = self.parts or "all"
            return self.set("gcd", "common")
        if self.take(r"\(not necessarily distinct\)|not necessarily distinct|unordered|\(unordered\)"):
            return True
        if self.take(r"nonnegative"):
            return self.set("zeros", 1)
        if self.take(r"(?:nonzero|positive)"):
            return True
        if self.text.startswith("(nonzero) "):
            self.text = self.text[10:]
            return True
        for text, one in (("(counting 1 as a prime)", "1 or "), ("(including 1)", "1 or "), ("(1 included)", "1 or "), ("or 1", "1 or "),
                          ("(with a single type of 1)", ""), ("(with a single type of part 1)", "")):
            if self.text.startswith(text) and self.parts:
                self.parts, self.text = one + self.parts, self.text[len(text):].lstrip(" ,")
                return True
        if self.parts and self.text.startswith(("(not including 1)", "(1 excluded)")):
            self.where.append("k>1")
            self.text = self.text[self.text.index(")") + 1:].lstrip(" ,")
            return True
        if match := self.take(rf"(?:parts )?(?:of |with |into |but with )?(?:exactly )?({NUMBER}|n|n\+1) (?:kinds|sorts|colors|types)(?: of (?:each )?parts?)?"):
            self.parts = self.parts or "all"
            return self.set("kinds", f"{match[1]}+0*k" if match[1].startswith("n") else number(match[1]))
        if match := self.take(r"(?:where|in which|such that|so that|with|and) ?(?:every|each|all) parts? (?:appears?|occurs?|is used|used|being used|repeated)"
                              rf" (at least|at most|no more than|not more than|more than|fewer than|less than|exactly) ({NUMBER}|once|twice|thrice) ?(?:times?)?"):
            times = {"once": 1, "twice": 2, "thrice": 3}.get(match[2]) or number(match[2])
            sign = {"at least": ">=", "more than": ">", "fewer than": "<", "less than": "<", "exactly": "="}.get(match[1], "<=")
            return self.multiplicity(sign, times)
        if match := self.take(r"(?:in which|where|with|such that|having|so that) (?:no part|no parts|none of the parts?) (?:appears?|occurs?|being used|is used|is repeated|occurring|appearing|used)"
                              rf" (more than|at least|exactly) ({NUMBER}|once|twice|thrice) ?(?:times?)?"):
            times = {"once": 1, "twice": 2, "thrice": 3}.get(match[2]) or number(match[2])
            return self.multiplicity({"more than": "<=", "at least": "<", "exactly": "<>"}[match[1]], times)
        if match := self.take(r"(?:having|with|that have) no parts? (?:with|of) multiplicity (\d+)"):
            return self.multiplicity("<>", int(match[1]))
        if match := self.take(r"(?:into parts )?with multiplicity not larger than (\d+)"):
            return self.multiplicity("<=", int(match[1]))
        if match := self.take(r"each (?:power|part|one) (?:being )?used at most (\w+)(?: times)?"):
            times = {"once": 1, "twice": 2, "thrice": 3}.get(match[1]) or number(match[1])
            return self.multiplicity("<=", times)
        if self.take(r"with at least one part of each (?:type|kind|size)"):
            self.each_type = True
            return True
        if match := self.take(r"(?:,? ?the |in which the |where the |with |whose |with the )?(?:least|smallest)(?: part)?(?: being| is| equal to| =)? ?(\d+)"):
            self.where.append(f"k>={match[1]}")
            return self.set("with", match[1])
        if match := self.take(r"(?:,? ?the |in which the |where the |with |whose |with the )?(?:greatest|largest)(?: part)?(?: being| is| equal to| =)? ?(\d+)"):
            self.where.append(f"k<={match[1]}")
            return self.set("with", match[1])
        if match := self.take(r"(?:,? ?the |in which the |where the |with |whose |with the )?(least|smallest|greatest|largest)(?: part)?(?: being| is)? "
                              r"(?:an? |congruent to )?(odd|even|prime|square|squarefree|(?:multiple of (?P<m>\d+))|(?:(?P<r>\d+) mod (?P<q>\d+)))(?: number)?"):
            formula = {"odd": "k%2=1", "even": "k%2=0", "prime": "isprime(k)", "square": "issquare(k)", "squarefree": f"{MU}<>0"}.get(match[2])
            formula = formula or (f"k%{match['m']}=0" if match["m"] else f"k%{match['q']}={match['r']}")
            return self.set("least" if match[1] in ("least", "smallest") else "greatest", formula)
        if match := self.take(r"(?:none being|(?:that )?(?:do not|don't) contain|not containing|with no parts?(?: equal to)?|without (?:any )?parts?(?: of size)?|with no) (\d+)'?s?(?: as a part)?"):
            self.where.append(f"k<>{match[1]}")
            return True
        if match := self.take(r"(?:that contain|containing|which contain) (\d+) as a part"):
            return self.set("with", match[1])
        if match := self.take(r"(?:in which|such that|with|where|having) no parts? (?:are|is|being)?(?: an?)? ?(?:multiples?|divisible) (?:of|by) (\d+)"):
            self.where.append(f"k%{match[1]}<>0")
            return True
        if match := self.take(r"\(no parts? (?:is|are) (?:a )?multiples? of (\d+)\)"):
            return True
        if self.parts and (found := self.residue_class(r"(?:that are )?of the form ", remainders) or
                           self.residue_class(r"(?:that are |which are )?(?:congruent to |== ?|equal to )", congruent)):
            rest, modulus = found.split(" mod ")
            self.where.append("+".join(f"(k%{modulus}={one})" for one in rest.split(",")) + ">0")
            return True
        if match := self.take(r"(?:in which |with |having |such that )?at least (?:one|1) (?:part is (?:a |an )?(?:multiple of |divisible by )?(\d+|odd|even|prime)|(odd|even|prime) part|part that is (?:a )?multiple of (\d+))"):
            kind = match[1] or match[2] or match[3]
            own = {"odd": "1 mod 2", "even": "0 mod 2", "prime": "primes"}.get(kind, f"0 mod {kind}")
            self.parts = f"{own} and {self.parts or 'all'}"
            return not self.where
        if match := self.take(r"(?:with |where |in which |such that )?(?:each|every) part (?:occurs|occurring|appears|appearing) an (odd|even) number (?:\(or (?:zero|0)\) )?(?:of )?times"):
            return self.set("times", f"(m=0)+(m%2={int(match[1] == 'odd')})>0")
        if match := self.take(r"(?:with |where |in which )(?:each|every) part (?:occurs|appears) a prime number (?:\(or (?:zero|0)\) )?(?:of )?times"):
            return self.set("times", "(m=0)+isprime(m)")
        if self.take(r"(?:with |where |in which )?no part occurs just once"):
            return self.set("times", "m<>1")
        if match := self.take(r"(?:with |where |in which |such that )?(?:each|every) part k occurs (at least|at most|more than|fewer than) k times"):
            return self.set("times", f"(m=0)+(m{ {'at least': '>=', 'at most': '<=', 'more than': '>', 'fewer than': '<'}[match[1]] }k)>0")
        if match := self.take(r"(?:with |where |in which )(?:each|every) part (?:occurs|appears) ((?:\d+,? )+(?:or|and) \d+) times"):
            return self.set("times", "(m=0)" + "".join(f"+(m={m})" for m in re.findall(r"\d+", match[1])) + ">0")
        for pattern, formula in CONDITIONS:
            if match := self.take(r"(?:and )?(?:with )?(?:all )?(?:parts? )?" + pattern.pattern):
                self.parts = self.parts or "all"
                self.where.append(fill(formula, match))
                return True
        return False

    def multiplicity(self, sign, times):
        if sign == "<=":
            return self.set("each", times)
        if sign == "<":
            return self.set("each", times - 1)
        return self.set("times", f"m<>{times}" if sign == "<>" else f"(m=0)+(m{sign}{times})>0")

    def read(self):
        """Whether all of the text could be read"""
        self.other, self.each_type = None, False
        while self.text:
            if self.take(r"into (?=at least one)|and(?= at least one)"):
                continue
            if self.count() or self.modifier() or self.noun():
                continue
            if self.take(r"into|in|as|(?:a |the |an )?(?:ordered |unordered )?sums? of|parts(?= (?:>|<|=|from|prime))|and|using|with|an?") and self.text:
                continue
            if not self.named_sequence():
                return False
        return True


def set_of_parts(reader, parts):
    """All of the sets joined, with the conditions of the reader"""
    if not reader.where:
        return parts
    conditions = reader.where[0] if len(reader.where) == 1 else "*".join(f"({formula})" for formula in reader.where)
    if parts == "all":
        bound = re.fullmatch(r"k<(=?)(\d+)", conditions)
        if bound:  # a finite list, which is a linear recurrence
            last = int(bound[2]) - (not bound[1])
            return ",".join(map(str, range(1, last + 1))) if 0 < last <= 40 else f"if {conditions}"
        return f"if {conditions}"
    pieces = []
    for piece in parts.split(" or "):
        left, _, where = piece.partition(" where ")
        pieces.append(f"{left} where {f'({where})*({conditions})' if where else conditions}")
    return " or ".join(pieces)


def clean(name):
    """The name without comments and other definitions after it"""
    name = name.strip().rstrip(".")
    name = re.split(r"; |\. |, cf\.? [^A]|, or (?=[a-z]+ )| - _| \[(?=[A-Z])", name)[0]
    name = re.sub(r",? \(?(?:cf\.|see) ?(A\d{6})\)?$", r" (\1)", name)
    name = re.sub(r",? also .*", "", name)
    return re.sub(r"\s+", " ", name).strip()


def whole(text):
    text = re.sub(r"^(?:the )?triangular numbers? ", "", text.strip())
    if "n" in text and re.fullmatch(r"[\dn+\-*^()/ ]+", text):  # a formula, with the signs for products
        text = text.replace(" ", "")
        text = re.sub(r"(?<=[\dn)])(?=\()|(?<=\d)(?=n)|(?<=\))(?=[\dn])", "*", text)
        return "" if text == "n" else text.strip("()") if re.fullmatch(r"\([^()]*\)", text) else text
    if re.fullmatch(r"(?:the )?n-th triangular number", text):
        return "n*(n+1)/2"
    if match := re.fullmatch(r"(?:the )?n-th (.+?)(?: numbers?)?", text):
        return f"{INDEXED[match[1]]}(n)" if match[1] in INDEXED else None
    for pattern, formula in WHOLES:
        if match := pattern.fullmatch(text.strip()):
            return fill(formula, match)
    return None


def coins(name):
    """The rule for the ways to make change with a list of coins"""
    match = re.search(r"(?:change for n (?:US-|US |Euro-|Danish )?(?:cents?|kroner|pence|Dollars)|pay n|partitions of n into parts) (?:using |with |into )?(?:coins? |parts |denominations )?(?:of )?"
                      r"(?:size |values? |denominations? )?\$?\{?(\d+(?:, ?\$?\d+)*(?:,? (?:and|or) \$?\d+)?)\}?(?: cents?| bills| pence)?(?: coins?)?(?: \(.*\))?", name)
    if not match or match.end() != len(name):
        return []
    return ["parts=" + ",".join(re.findall(r"\d+", match[1]))]


def rules(name):
    """The rules to try for a name, or []"""
    name = clean(name)
    if re.match(r"total ", name, re.IGNORECASE):  # of the parts, and not of the partitions
        return []
    if found := coins(name):
        return found
    # the shortest text for what is partitioned, as "n" in "n with no 1's"
    match = START.fullmatch(name)
    if not match or (of := whole(match["whole"])) is None:
        return []
    order = match["order"].lower()
    text = (match["rest"] or "").strip(" ,")
    if SOME_PARTS.search(text) or "ways" not in order and SUMS_AS_PARTS.match(text) and not POWERS_OF_2.match(text):
        return []
    reader = Reader(text)
    if match["strict"]:
        reader.set("each", 1)
    if not reader.read():
        return []
    options = dict(reader.options)
    ordered = order.startswith(("composition", "ordered")) or "ordered sum" in text.replace("unordered", "") or " ordered relatively" in text
    written = "ways" in order and not re.search(r"distinct|unordered|partition|change", name) and not ordered
    found = []
    sets = [set_of_parts(reader, reader.parts or "all")]
    if reader.other:  # first the sequence that the name says, and then what its words say
        sets = [set_of_parts(reader, ("1 or " if sets[0].startswith("1 or ") else "") + reader.other)] + sets
    for parts in sets:
        for composition in ((True,) if ordered else (False, True) if written else (False,)):
            if rule := rule_for(parts, dict(options), composition, reader.each_type, of):
                found += [one for one in rule if one not in found]
    return found


def rule_for(parts, options, composition, each_type, of):
    zeros = options.pop("zeros", None)
    shift = 0
    if each_type:
        if re.fullmatch(r"[\d,]+ mod \d+", parts):
            left, modulus = parts.split(" mod ")
            parts = " and ".join(f"{r} mod {modulus}" for r in left.split(","))
        elif re.fullmatch(r"[\d,]+", parts):
            shift = sum(map(int, parts.split(",")))
        elif parts == "if k<=n":
            shift = "n*(n+1)/2"
        else:
            return []
    if shift:
        of = f"{of or 'n'}-{shift}"
    if "kinds" in options and re.fullmatch(r"[\d,]+", parts):
        parts = ",".join(f"{part}" for part in parts.split(",") for _ in range(options.pop("kinds")))
    if composition and zeros:
        if "count" not in options and "count<" not in options:
            return []
        options["zeros"] = 1
    elif zeros and "count" in options and isinstance(options["count"], int) and "each" not in options:
        options["count<"] = options.pop("count")
    elif zeros and isinstance(options.get("count"), int) and options.get("each") == 1:  # with one 0 at most
        count = options.pop("count")
        options["count"] = f"(j={count})+(j={count - 1})>0"
    elif zeros:
        return []
    # exactly n parts: take 1 from each, and at most n are left. At most n parts: as many as with parts up to n, and for
    # those the engine finds all terms at once
    if parts == "all" and not composition and options in ({"count": "j=n"}, {"count": "j<=n"}):
        of = f"{of or 'n'}-n" if options.pop("count") == "j=n" else of
        parts = "if k<=n"
    # at most c parts: as many as with parts up to c, which is a linear recurrence
    if parts == "all" and not composition and set(options) == {"count<"} and options["count<"] <= 40:
        parts = ",".join(map(str, range(1, options.pop("count<") + 1)))
    rule = [] if parts == "all" else [f"parts={parts}"]
    for key, value in options.items():
        rule.append({"count<": "count<=", "count>": "count>="}.get(key, key + "=") + str(value))
    if composition:
        rule.append("order=composition")
    if of:
        rule.append(f"of={of}")
    return [";".join(rule) or "parts=all"]
