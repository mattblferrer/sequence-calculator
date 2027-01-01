"""Formulas and searches for sequences of the family FF that have no name or program that the scripts can read. FORMULAS are in the
languages of src/native/transforms.cpp and formulas.cpp, for transforms.py, and SEARCHES in that of number_table.cpp, for
number_searches.py. Both compare each with all published terms. They are what the name of the entry says, written out.
"""

SQUAREFREE, SEMIPRIME, PRIME_POWER = "A008966(k)", "A001222(k)=2", "A001221(k)=1"
ODD_OMEGA = "A001222(k)%2=1"            # an odd number of prime factors, with multiplicity
COMPOSITE = "1-isprime(k)"
FERMI_DIRAC = "and(A001221(k)=1,digitsum(A001222(k),2)=1)"  # p^(2^i)

# n is c^g for the largest g = GCD_OF_EXPONENTS and no larger one, and n^(1/j) for its divisors j. For n = 1, it is 0
GCD_OF_EXPONENTS = "gcdprimes(n,e)"
ROOT = "prodprimes(n,p^(e/j))"

# Factorizations of x into factors with the gcd 1: from Möbius inversion over the numbers that divide all factors
COPRIME = "(sumdiv(m,A007947({x}),A008683(m)*factorizations(k,{x},k%m=0))-({x}=1))"

SIGNATURE = "A025487(n)"                # the least number with each prime signature


def factorizations(y, x="n"):
    return f"factorizations(k,{x},{y})"


def strict(y, x="n"):
    return f"strictfactorizations(k,{x},{y})"


def ordered(y, x="n"):
    return f"orderedfactorizations(k,{x},{y})"


def fitting(condition):
    """Factorizations where this is true for each two factors j <= k"""
    return f"fittingfactorizations(j,k,n,{condition})"


# ---- divisors j of k, by the exponent f of p in j and the exponent e in k ----

IN_J = "sum(m=1,e,j%p^m=0)"
KINDS = {
    "unitary": "gcd(j,k/j)=1",
    "nonunitary": "gcd(j,k/j)>1",
    "biunitary": f"prodprimes(k,2*{IN_J}<>e)",
    "infinitary": f"prodprimes(k,bitand(e,{IN_J})={IN_J})",
    "noninfinitary": f"1-prodprimes(k,bitand(e,{IN_J})={IN_J})",
    "exponential": f"prodprimes(k,if(j%p=0,e%max(1,{IN_J})=0,0))",
    "coreful": "A007947(j)=A007947(k)",
}


# Their sums, as formulas that number_table.cpp calculates for many k at once
UNITARY_SUM = "prodprimes(k,p^e+1)"
INFINITARY_SUM = "prodprimes(k," + "*".join(f"if(floor(e/{2**i})%2=1,p^{2**i}+1,1)" for i in range(6)) + ")"
SUMS = {
    "unitary": UNITARY_SUM,
    "nonunitary": f"(A000203(k)-{UNITARY_SUM})",
    "biunitary": "prodprimes(k,(p^(e+1)-1)/(p-1)-if(e%2=0,p^floor(e/2),0))",
    "infinitary": INFINITARY_SUM,
    "noninfinitary": f"(A000203(k)-{INFINITARY_SUM})",
    "exponential": "prodprimes(k,sumdiv(j,e,p^j))",
    "coreful": "prodprimes(k,(p^(e+1)-p)/(p-1))",
}


def zumkeller(kind, ways=">0"):
    """Can these divisors be split into two sets with the same sum? Each way counts twice, for the two sets."""
    total = SUMS[kind]
    # k is one of these divisors, except of those that aren't unitary or infinitary, so the half has to be at least k. An
    # exponential divisor is coreful too, and that sum is quicker
    enough = f"{total}>0" if kind.startswith("non") else f"{SUMS['coreful' if kind == 'exponential' else kind]}>=2*k"
    return f"if {enough}; if {total}%2=0; if divisorsets(j,k,{total}/2,if({KINDS[kind]},j,0)){ways}"


def practical(kind):
    """Is every number up to their sum the sum of some of these divisors? Then 2 is one, so all but 1 are even, and k - 1 is one"""
    return (f"if or(k=1,k%2=0); if {SUMS[kind]}>=2*k-1; "
            f"if divisorsums(j,k,if({KINDS[kind]},j,0))=1+{SUMS[kind]}")


def proper_sets(kind):
    """The sets of these divisors, without k itself, that add up to k"""
    return f"divisorsets(j,k,k,if(j<k,if({KINDS[kind]},j,0),0))"


NOT_A_POWER_OF_2 = "if digitsum(A000005(k),2)>1"
NOT_SQUAREFREE = "if A008966(k)=0"
PRACTICAL_J = "divisorsums(k,j,k)=1+A000203(j)"
ZUMKELLER_J = "if(A000203(j)%2=0,divisorsets(k,j,A000203(j)/2,k)>0,0)"
# the sum of all divisors is odd or even, so this is what is left if two sets have sums that are as close as possible
# If n isn't smaller than the sum of the others, it has all of these on the other side
ZUMKELLER_DEFICIENCY = "if(A000203(n)<2*n,2*n-A000203(n),A000203(n)-2*greatest(j=floor(A000203(n)/2),divisorsets(k,n,j,k)>0))"

FORMULAS = {
    # factorizations
    45778: strict(1),
    50323: strict(1, SIGNATURE),
    50325: factorizations(SQUAREFREE, SIGNATURE),
    50326: strict(SQUAREFREE),
    50327: strict(SQUAREFREE, SIGNATURE),
    50329: ordered(SQUAREFREE, SIGNATURE),
    50330: factorizations(ODD_OMEGA),
    50331: factorizations(ODD_OMEGA, SIGNATURE),
    50332: strict(ODD_OMEGA),
    50333: strict(ODD_OMEGA, SIGNATURE),
    50334: ordered(ODD_OMEGA),
    50335: ordered(ODD_OMEGA, SIGNATURE),
    # with parentheses: as many kinds of a factor as it has factorizations itself
    50337: factorizations("A001055(k)", SIGNATURE),
    50339: f"factorizations(j,{SIGNATURE},{factorizations('A001055(k)', 'j')})",
    50341: f"factorizations(m,{SIGNATURE},factorizations(j,m,{factorizations('A001055(k)', 'j')}))",
    50346: f"strictfactorizations(j,{SIGNATURE},{strict(1, 'j')})",
    50348: f"strictfactorizations(m,{SIGNATURE},strictfactorizations(j,m,{strict(1, 'j')}))",
    50350: f"strictfactorizations(i,{SIGNATURE},strictfactorizations(m,i,strictfactorizations(j,m,{strict(1, 'j')})))",
    50355: ordered("A074206(k)", SIGNATURE),
    50357: f"orderedfactorizations(j,{SIGNATURE},{ordered('A074206(k)', 'j')})",
    50359: f"orderedfactorizations(m,{SIGNATURE},orderedfactorizations(j,m,{ordered('A074206(k)', 'j')}))",
    50364: ordered(PRIME_POWER, SIGNATURE),
    50371: factorizations(COMPOSITE, SIGNATURE),
    50373: strict(COMPOSITE, SIGNATURE),
    50375: ordered(COMPOSITE, SIGNATURE),
    50380: ordered(FERMI_DIRAC, SIGNATURE),
    77565: fitting("A046523(j)<>A046523(k)"),
    281116: COPRIME.format(x="n"),
    301830: factorizations(2),
    303553: f"-sumdiv(j,max(1,{GCD_OF_EXPONENTS}),if(j>1,A008683(j)*A001055({ROOT}),0))",
    316441: factorizations(-1),
    # the b-files of these two are wrong from n = 900 on (D40)
    318749: fitting("and(j<k,gcd(j,k)>1)"),
    319786: fitting("gcd(j,k)>1"),
    319058: f"sumdiv(j,max(1,{GCD_OF_EXPONENTS}),A008683(j)*{COPRIME.format(x=ROOT)})",
    320439: factorizations("gcdprimes(k,A000720(p))=1"),
    322075: factorizations("and(A008966(k),1-isprime(k))"),
    322353: strict(SEMIPRIME),
    322452: factorizations("A001221(k)>1"),
    322453: factorizations("or(isprime(k),gcdprimes(k,e)>1)"),
    322794: fitting("A001222(j)=A001222(k)"),
    326514: fitting("A001222(j)<>A001222(k)"),
    326515: fitting("A056239(j)*A001222(k)=A056239(k)*A001222(j)"),
    326516: fitting("A056239(j)*A001222(k)<>A056239(k)*A001222(j)"),
    327399: fitting("or(j=k,gcd(j,k)=1)"),
    327400: f"if(n=1,1,{COPRIME.format(x='n')}+A000005({GCD_OF_EXPONENTS}))",
    327517: f"{fitting('gcd(j,k)=1')}-(n>1)",
    327658: f"A001055(n)-{COPRIME.format(x='n')}",
    327695: f"if(n=1,0,{fitting('or(j=k,gcd(j,k)=1)')}-A000005({GCD_OF_EXPONENTS}))",
    328855: factorizations("A001221(k)%2=1"),
    328856: strict("A001221(k)%2=1"),
    331023: f"numerator(A001055(n)/{strict(1)})",
    331024: f"denominator(A001055(n)/{strict(1)})",
    339661: strict("and(A008966(k),A001222(k)=2)"),
    339742: strict("and(A008966(k),A001222(k)<=2)"),
    339839: strict("A001222(k)<=2"),
    339846: f"(A001055(n)+{factorizations(-1)})/2",
    339887: factorizations("and(A008966(k),A001222(k)<=2)"),
    342086: f"sumdiv(j,n,{strict(1, 'j')})",
    353303: factorizations("A156552(k)%3=0"),
    353304: factorizations("A156552(k)%3=0", "n^2"),
    353334: factorizations("and(A001222(k)%2=0,A056239(k)%2=0)", "n^2"),
    354911: f"if(A001221(n)=1,0,{factorizations(PRIME_POWER)})",
    359779: f"inverse_dirichlet(terms(1,{factorizations('prodprimes(k,e<p)')}))",
    359785: f"inverse_dirichlet(terms(1,{factorizations(SEMIPRIME)}))",
    359786: f"inverse_dirichlet(terms(1,{strict(SEMIPRIME)}))",
    376657: factorizations("1-A008966(k)"),
    376679: strict("1-A008966(k)"),
    401697: strict("prodprimes(n,bitand(e,sum(m=1,e,k%p^m=0))=sum(m=1,e,k%p^m=0))"),
    401733: fitting("A000005(j)=A000005(k)"),
    401734: fitting("A046523(j)=A046523(k)"),
    # sets of divisors
    173493: "sum(j=1,floor(sqrt(A000203(n))),divisorsets(k,n,j^2,k)>0)",
    193279: "divisorsums(k,n,if(k<n,k,0))-1",
    327832: f"maxdiv(j,n,if({PRACTICAL_J},j,1))",
    342400: "divisorsums(k,n,if(gcd(k,n/k)=1,k,0))-1",
    364767: f"sumdiv(j,n,{PRACTICAL_J})",
    376882: f"proddiv(j,n,if({ZUMKELLER_J},j,1))",
    378447: "divisorsums(k,n,k)-divisorsums(k,n,if(k<n,k,0))",
    378451: "inverse_dirichlet(terms(1,divisorsums(k,n,k)-1))",
    378539: f"sumdiv(j,n,{ZUMKELLER_J})>0",
    378647: f"dirichlet(terms(1,A074206(n)),terms(1,{ZUMKELLER_DEFICIENCY}))",
    378648: f"dirichlet(terms(1,if(n=1,1,2*A074206(n))),terms(1,{ZUMKELLER_DEFICIENCY}))",
    103977: ZUMKELLER_DEFICIENCY,
    307224: "product(j=1,A000203(n),divisorsets(k,n,j,k))",
    385646: "divisorsums(k,n,if(isprime(k),k,0))-1",
    # records of multiplicative functions, given by their values at n^k for a prime n
    293185: "multiplicative_records(k+k%2)",
    306736: "multiplicative_records(2^sumprimes(k,digitsum(e,2)))",
    307845: "multiplicative_records(2^A001221(k))",
    309015: "multiplicative_records(if(n<4,k+1,1))",
    309141: "multiplicative_records(k+1,1,2)",
    318278: "multiplicative_records(A000005(k))",
    322484: "multiplicative_records(floor((k+3)/2))",
    325839: "multiplicative_records(floor((k+1)/2))",
    326312: "skip(multiplicative_records(k+1,n%3=2),1)",
    326313: "skip(multiplicative_records(k+1,n%4=3),1)",
    326314: "skip(multiplicative_records(k+1,n%6=5),1)",
    335386: "multiplicative_records(if(or(k=3,k=6),4,2))",
    335850: "multiplicative_records(max(1,k-1))",
    343734: "multiplicative_records(k+1,n>3)",
    343737: "multiplicative_records(k+1,n>5)",
    348342: "multiplicative_records(k+1,1,2^digitsum(k,2))",
    # the entry has 1 instead of 0 as the value at 1, so 4 with the value 1 is no record
    348632: "prepend(skip(multiplicative_records(k+1,1,A000005(k)),2),1)",
    349111: "multiplicative_records(((n^(k+1)-1)/(n-1)-n)/n^k)",
    374907: "multiplicative_records((k+2)/2)",
}

ZUMKELLER = "numbers 1; if A000203(k)%2=0; if A000203(k)>=2*k; if divisorsets(j,k,A000203(k)/2,j)>0"

SEARCHES = {
    # properties of k alone
    83207: ZUMKELLER,
    175582: f"{ZUMKELLER}; give A000203(k)/2",
    175591: f"{ZUMKELLER}; give A000203(k)/2-k",
    286652: f"numbers 1; {practical('unitary')}",
    287173: f"numbers 1; {NOT_SQUAREFREE}; {practical('unitary')}",
    290467: f"numbers 1; if ({UNITARY_SUM}-k)%2=0; if A001221(k)>1; "
            f"if divisorsets(j,k,({UNITARY_SUM}-k)/2,if(j<k,if(gcd(j,k/j)=1,j,0),0))>0",
    334898: f"numbers 1; {practical('biunitary')}",
    334901: f"numbers 1; {practical('infinitary')}",
    335140: f"numbers 1; {NOT_SQUAREFREE}; if {UNITARY_SUM}>=2*k; if {proper_sets('unitary')}>0",
    335142: f"numbers 1; {zumkeller('nonunitary')}",
    335143: f"numbers 1; {zumkeller('nonunitary', '=2')}",
    335197: f"numbers 1; {zumkeller('infinitary')}",
    335198: f"numbers 1; {NOT_A_POWER_OF_2}; {zumkeller('infinitary')}",
    335199: f"numbers 1; {zumkeller('infinitary', '=2')}",
    335201: f"numbers 1; {NOT_SQUAREFREE}; {zumkeller('unitary')}",
    335215: f"numbers 1; {zumkeller('biunitary')}",
    335219: f"numbers 1; {zumkeller('exponential', '=2')}",
    335935: f"numbers 1; {NOT_A_POWER_OF_2}; if {INFINITARY_SUM}>=2*k; if {proper_sets('infinitary')}>0",
    339979: f"numbers 1; {zumkeller('coreful')}",
    339980: f"numbers 1; {zumkeller('coreful', '=2')}",
    348527: f"numbers 1; {zumkeller('noninfinitary')}",
    365851: "numbers 1; if or(k=1,k%2=0); if A000203(k)>=2*k-1; if divisorsums(j,k,j)=1+A000203(k); give A000005(k)",
    # records
    55722: "numbers 1; record A001158(k)/k",
    65386: "numbers 1; record k-A000010(k); give k-A000010(k)",
    66050: "numbers 1; record A000203(k)/A000005(k)",
    240092: "numbers 1; record A000203(k)%k",
    329882: f"numbers 1; record (A000203(k)-{UNITARY_SUM})/k",
}


def numbers(*conditions, first=1):
    return "; ".join([f"numbers {first}", *(condition if condition.startswith(("prime ", "give ")) else f"if {condition}" for condition in conditions)])


def powerful(*conditions):
    return numbers(*conditions).replace("numbers 1", "powerful")


def smooth(largest_prime, *conditions):
    return numbers(*conditions).replace("numbers 1", f"smooth {largest_prime}")


def runs(condition, length, step=1, *more):
    """The first of so many numbers in a row for which this is true, where x stands for the number"""
    return numbers(*more, *(condition.replace("x", f"(k+{i})" if i else "k") for i in range(0, length * step, step)))


# ---- powers r^m, for the r that isn't a power itself. The exponents of r are those of the power divided by m = G ----

G = "gcdprimes(k,e)"
LEAST, MOST = "minprimes(k,e)", "maxprimes(k,e)"
OF_SQUAREFREE = (f"{LEAST}={MOST}", "A001221(k)>1")      # r is squarefree and not prime
OF_WEAK = (f"{MOST}>{G}", f"{LEAST}={G}")                # r is neither squarefree nor squareful
PRIMORIAL_KERNEL = "A006530(k)<A053669(k)"
WITH_A_GAP = "A053669(k)<A006530(k)"                   # a prime below the largest one is missing
CUBES = "sumprimes(k,e>2)"                               # how many cubes of primes divide k


def powers(*conditions, least=2):
    return numbers(*conditions).replace("numbers 1", f"powers {least}")


SEARCHES |= {
    62770: numbers("k>1", f"{LEAST}={MOST}"),
    62320: numbers("A008966(k)=0", "give k^2"),
    72774: numbers(f"or(k=1,{LEAST}={MOST})"),
    72775: numbers(f"or(k=1,{LEAST}={MOST})", "give A007947(k)"),
    72777: powers(f"{LEAST}={MOST}", "k>1"),
    303606: powers(*OF_SQUAREFREE),
    365745: powers(*OF_SQUAREFREE, "A000720(A006530(k))>A001221(k)"),
    # r can also be squarefree if the power is one of r^2, r^3, ... itself
    366854: powers("A001221(k)>1", f"or({MOST}>{G},and({G}>3,1-isprime({G})))"),
    # with the primes up to 53, they would be above 4 * 10^18, where the search stops
    380543: smooth(47, PRIMORIAL_KERNEL, f"{LEAST}=1", f"{MOST}>1"),
    386294: numbers(f"{LEAST}=1", f"{MOST}>1", WITH_A_GAP),
    389678: powers(*OF_WEAK, WITH_A_GAP),
    389695: powers(*OF_WEAK, "k<>A046523(k)"),
    389776: powers(f"{G}>3", *OF_SQUAREFREE, f"{G}%2=0", least=4),
    389864: powers(f"{MOST}>{G}"),
    390055: numbers(*OF_WEAK),
    390126: powers(f"{G}<4", *OF_SQUAREFREE),
    390127: powers(f"{G}>3", *OF_SQUAREFREE, least=4),
    390379: powers(f"{G}<4", *OF_WEAK),
    390381: powers(f"{G}>3", *OF_WEAK, least=4),
    390955: powers("k%2=1", *OF_SQUAREFREE),
    390956: powers("k%2=0", *OF_SQUAREFREE),
    392069: powers(*OF_WEAK, f"{CUBES}=1"),
    392098: powers(*OF_WEAK, f"{CUBES}>1"),
    392423: powers("k%2=1", *OF_WEAK),
    392424: powers("k%2=0", *OF_WEAK),
    392741: powers(*OF_SQUAREFREE, "A001221(k)>2"),
    362594: numbers("A008966(k)=0", "A001221(k)>1", "prodprimes(k,e%2)"),
}


# ---- the same property for several numbers in a row, or for none near k ----

BALANCED = "A000005(x)=2^(A001221(x)+1)"                   # as many unitary divisors as others
AS_MANY_ODD = "sumprimes(x,1-2*(e%2))=0"                   # as many odd exponents as even ones
TOTIENT = "sumtotient(j,x,1)>0"
OF_5_SMOOTH = "prodprimes({x},if(p<6,e+1,1))"              # the number of 5-smooth divisors
SQUAREFREE_SEMIPRIME = "and(A008966(x),A001222(x)=2)"
BRILLIANT = "and(A001222(x)=2,A055642(A020639(x))=A055642(A006530(x)))"


def alone(most):
    """No other squarefree number is this close"""
    return [f"if(k>{i},A008966(k-{i}),0)+A008966(k+{i})=0" for i in range(1, most + 1)]


SEARCHES |= {
    # with exactly this many primes, and a sum of them that has a common factor with k, or none
    number: numbers(f"A001222(k)={primes}", f"gcd(k,A001414(k)){compared}1") for number, primes, compared in [
        (110188, 3, ">"), (110227, 4, "="), (110228, 4, ">"), (110229, 5, "="), (110230, 5, ">"), (110231, 6, "="), (110232, 6, ">"),
        (110296, 8, "="), (110297, 8, ">")]
}
SEARCHES |= {
    268331: numbers("A008966(k)", *alone(2)),
    268332: numbers("A008966(k)", *alone(3)),
    333020: runs(TOTIENT, 3, 2, "k%2=0"),
    335328: runs(BALANCED, 2),
    355711: numbers(*(f"{OF_5_SMOOTH.format(x='k')}={OF_5_SMOOTH.format(x=f'(k+{i})')}" for i in (1, 2))),
    376949: numbers("A001222(k)=5", "A008966(k)", *(SQUAREFREE_SEMIPRIME.replace("x", f"(k{i})") for i in ("-1", "+1")), first=2),
    85706: numbers("A008966(k)", *(BRILLIANT.replace("x", f"(k{i})") for i in ("-1", "+1")), first=2),
}


# ---- sums, counts and means of divisors ----

def primitive(bound):
    """Is sigma(d)*k/d smaller than this for all divisors d of k except k? The largest is for a d = k/p"""
    return f"A000203(k)*maxprimes(k,p*(p^e-1)/(p^(e+1)-1))<{bound}"


def in_kind(kind, d):
    """Is the number d, a formula in k, one of these divisors of k?"""
    exponent = f"sum(m=1,e,({d})%p^m=0)"
    fits = {"biunitary": f"2*{exponent}<>e", "infinitary": f"bitand(e,{exponent})={exponent}"}[kind]
    return f"prodprimes(k,{fits})"


def admirable(kind):
    """k is the sum of its other divisors of this kind, with a minus sign for one of them. Twice that one is the abundance"""
    abundance = f"({SUMS[kind]}-2*k)"
    return numbers(f"{SUMS[kind]}>2*k", f"{abundance}%2=0", f"(2*k)%max(1,{abundance})=0", f"{abundance}<2*k", in_kind(kind, f"{abundance}/2"))


INFINITARY_COUNT = "2^sumprimes(k,digitsum(e,2))"

SEARCHES |= {
    64598: numbers(f"{SUMS['nonunitary']}<k"),
    71927: "numbers 1; if A000203(k)>2*k; lowrecord A000203(k)/k",
    302570: f"numbers 1; if {UNITARY_SUM}>2*k; lowrecord {UNITARY_SUM}/k",
    293187: numbers(f"{SUMS['biunitary']}>3*k"),
    300664: numbers(f"{INFINITARY_SUM}>=3*k"),
    302574: numbers(f"{UNITARY_SUM}>2*k", f"prodprimes(k,{UNITARY_SUM}*p^e<=2*k*(p^e+1))"),
    307112: numbers("A000203(k)>3*k", primitive("3*k")),
    349180: numbers("A008966(k)=0", "denominator(prodprimes(k,e*(p-1)*p^e/(p^e-1)))=1"),
    319801: numbers("k%2=1", "sumdiv(j,k,and(2*j^2>=k,j^2<2*k))=0"),
    319802: numbers("k%2=0", "sumdiv(j,k,and(2*j^2>=k,j^2<2*k))=0"),
    334972: admirable("biunitary"),
    334974: admirable("infinitary"),
    361386: numbers(f"{INFINITARY_SUM}%{INFINITARY_COUNT}=0"),
    392437: numbers("k%6=3", "divisorsets(j,k,k/3,if(and(j>1,and(j<k,j<>k/3)),j,0))>0"),
    392438: numbers("k%2=0", "divisorsets(j,k,k/2,if(and(j>1,and(j<k,j<>k/2)),j,0))>0"),
}


# ---- others ----

SEARCHES |= {
    61304: "values 1 n*(n+1)/2; if A008966(k)",
    70755: "values 1 n*(n+1)*(n+2)/6; if A008966(k)",
    398750: "values 1 n*(n+1); if A008966(k)=0",
    374503: "values 2 n*(n+1)/2; if A008966(k-2); if A008966(k-1); if A008966(k+1); if A008966(k+2)",
    78613: numbers("sumprimes(k,(p%4=1)-(p%4=3))=0"),
    80197: smooth(13),
    80681: smooth(17),
    80683: smooth(23),
    122732: "sums 2 any 1 - 1 n^3; if A001222(k)=3",
    190402: numbers("A000010(k)=A000010(max(1,A003415(k)))", first=2),
    190403: numbers("A000203(k)=A000203(max(1,A003415(k)))", first=2),
    232724: numbers("not(isprime(k))", "A006530(k-A006530(k))>A006530(k)", first=2),
    293523: numbers("A008966(k)", "product(j=1,38,or(k<3^j,A008966(max(1,floor(k/3^j)))))"),
    329629: numbers("k%2=1", "A008966(k)", "prodprimes(k,A008966(A000720(p)))"),
    339561: numbers("A001222(k)%2=0", "strictfactorizations(j,k,and(A008966(j),A001222(j)=2))>0"),
}


# ---- the shape of the prime factorization, and numbers near k ----

def shape(*exponents, x="k"):
    """x has exactly these exponents, in any order"""
    return [f"A001221({x})={len(exponents)}", *(f"sumprimes({x},e={e})={exponents.count(e)}" for e in sorted(set(exponents)))]


def slopes(function, length, turn=">"):
    """So many values of the function in a row grow up to k, and then as many get smaller. With < it is the other way round"""
    at = [f"{function}(k{i:+})" if i else f"{function}(k)" for i in range(-length, length + 1)]
    other = "<" if turn == ">" else ">"
    return numbers(*(f"{x}{other if i < length else turn}{y}" for i, (x, y) in enumerate(zip(at, at[1:]))), first=length + 2)


def around(near, condition):
    return [condition.replace("x", f"(k{i:+})") for i in range(-near, near + 1) if i]


def is_square(x):
    return f"floor(sqrt({x}))^2={x}"


def is_cube(x):
    return f"prodprimes({x},e%3=0)"


LARGEST_DIVISOR = "(x/minprimes(x,p))"         # the largest one that isn't x itself
PRIME_BEFORE = "greatest(j=x-1,isprime(j))"

SEARCHES |= {
    # odd or squarefree numbers and others with given exponents
    48170: numbers("k%16^A001221(k)=0"),
    67885: numbers("A008966(k)", "A001221(k)=6"),
    112643: numbers("k%2=1", "A008966(k)", "A000203(k)>2*k"),
    121176: numbers("or(k=9,or(k=18,and(maxprimes(k,if(p=2,e,0))<4,maxprimes(k,if(p>2,e,0))<2)))"),
    123321: numbers("A001221(k)=7", "A001222(k)=7"),
    137257: numbers("gcd(k,prodprimes(k,e))>1"),
    179643: numbers(*shape(2, 2, 1)),
    179644: numbers(*shape(4, 1, 1)),
    179664: numbers(*shape(7, 1)),
    179667: numbers(*shape(5, 1, 1)),
    179669: numbers(*shape(4, 2, 1)),
    179672: numbers(*shape(6, 1, 1)),
    338325: numbers("prodprimes(k,or(e=2,e=3))"),
    # numbers in a row
    76760: slopes("A001222", 3),
    76762: slopes("A001221", 2),
    76773: slopes("A000010", 2, "<"),
    176350: runs("sumprimes(x,e=3)>0", 3),
    188296: numbers("A008966(k)=0", *around(2, "A008966(x)=0"), first=3),
    348076: runs(AS_MANY_ODD, 2),
    363681: numbers(*shape(1, 1, 1), *around(1, SQUAREFREE_SEMIPRIME), first=2),
    364766: numbers(*shape(1, 1, 1, 1), *around(2, "A008966(x)=0"), first=3),
    373287: numbers(f"{G}>1", *around(2, "A008966(x)"), first=3),
    373689: numbers(f"{G}>1", *around(3, "A008966(x)"), first=4),
    # sums of prime factors
    36345: numbers("A001414(k)>0", "A001414(k)%2=0", "k%A001414(k)=0"),
    74213: numbers("2*sumprimes(k,p)=sumprimes(k+1,p)"),
    89632: numbers(is_square("(1+A007947(k))")),
    216894: numbers("k>sumprimes(k,p)", is_square("(k-sumprimes(k,p))")),
    228126: numbers("A001414(k)=A001414(k+1)-1"),
    372455: numbers("sumprimes(k,p)=sumprimes(k+1,p)", "prime sumprimes(k,p)"),
    # sums and counts of divisors
    55164: numbers("A001222(k)>1", "k%4<>2", "A000203(k)%(k-A000010(k))=0"),
    69066: numbers(is_square("(8*(A000203(k)+A000010(k))+1)")),
    71348: numbers("A000203(k)<>A000010(k)", *(f"prime {f}(k){i:+}" for f in ("A000203", "A000010") for i in (1, -1)), first=6),
    73568: numbers("A000005(k)%(A000005(2*k+1)+A000005(2*k-1)+prodprimes(k,if(p=2,1,e+1))-5)=0", first=3),
    114070: numbers(is_cube("(A000203(k)+k)")),
    116008: numbers(is_cube("(k+A000203(k)+A000010(k))")),
    116013: numbers(is_cube("(k+A000203(k)+A000203(A000203(k)))")),
    302573: numbers(f"{UNITARY_SUM}>2*k", f"({UNITARY_SUM}-2*k)*maxprimes(k,p^e)<2*k"),
    340109: numbers("prodprimes(k,(p^(e+1)-1)/(p-1)-1)>3*k"),
    341604: numbers("A000203(A003961(k))>=2*A003961(k)", "sumdiv(j,k,A000203(A003961(j))>=2*A003961(j))=1",
                    "sumdiv(j,k,and(A000203(j)>=2*j,sumdiv(m,j,and(m<j,A000203(m)>=2*m))=0))=1"),
    388019: numbers("A000203(k)>=3*k", primitive("3*k")),
    # others
    58079: numbers("isprime(k)", f"gcd(binomial(k,{PRIME_BEFORE.replace('x', 'k')}),"
                   f"binomial({PRIME_BEFORE.replace('x', 'k')},{PRIME_BEFORE.replace('x', '(' + PRIME_BEFORE.replace('x', 'k') + ')')}))=1", first=5),
    280011: numbers("A001221(k)>2", "sum(j=1,A001221(k)-2,sumprimes(k,if(r=j+2,p,0))%sumprimes(k,if(r=j+1,p,0))<>sumprimes(k,if(r=j,p,0)))=0"),
    399610: numbers(is_square(f"({LARGEST_DIVISOR.replace('x', '(k-1)')}+{LARGEST_DIVISOR.replace('x', 'k')})"),
                    is_square(f"({LARGEST_DIVISOR.replace('x', 'k')}+{LARGEST_DIVISOR.replace('x', '(k+1)')})"), first=3),
    400864: numbers("sumdiv(j,k,and(j*A000005(j)=k,and(k%A000005(k)=0,and(j%A000005(j)=0,A000005(j/A000005(j))=A000005(A000005(j))))))>0"),
}


# ---- powerful numbers, and the smooth ones with only the first few primes ----

EXPONENTIAL_UNITARY = "prodprimes(k,sumdiv(m,e,if(gcd(m,e/m)=1,p^m,0)))"


def deficient_with_abundant_divisor(total):
    return powerful(f"{total}<2*k", f"sumdiv(j,k,{total.replace('(k,', '(j,')}>2*j)>0")


SEARCHES |= {
    65772: powers("A001221(k)=1", "isprime(prodprimes(k,2*e+1))", "1-isprime(prodprimes(k,(p^(2*e+1)-1)/(p-1)))"),
    76292: powers(f"{LEAST}={MOST}"),
    248021: powers("gcd(k,A000203(k))>1"),
    319163: powers("k>1", f"gcdof(j=1,{MOST},sumprimes(k,e=j))=1"),
    319165: powers("gcdprimes(k,A000720(p))>1"),
    380456: powers("A001221(k)>1", WITH_A_GAP),
    386762: powers(*OF_WEAK),
    388549: powers(f"{G}>2", *OF_WEAK, least=3),
    349181: numbers("A008966(k)=0", "prodprimes(k,max(1,e))>2",
                    "denominator((prodprimes(k,max(1,e))-1)/(prodprimes(k,1+sum(i=2,e,1/p^i))-1))=1"),
    355462: powerful("A001221(k)=2"),
    369567: powerful("prodprimes(k,digitsum(e,2)=1)"),
    374289: powerful("gcd(k,6)=1"),
    374290: powerful("gcd(k,30)=1"),
    383698: powerful("prodprimes(k,sumdiv(m,e,if(A008966(m),p^m,0)))>2*k"),
    384418: powerful("prodprimes(k,A008966(e))"),
    384419: numbers("A001221(k)<2", "prodprimes(k,A008966(e))"),
    389298: deficient_with_abundant_divisor(SUMS["exponential"]),
    389331: deficient_with_abundant_divisor(EXPONENTIAL_UNITARY),
    389502: powerful(f"{SUMS['coreful']}%prodprimes(k,e)<>0"),
    51037: smooth(5),
    51038: smooth(11),
    86297: smooth(7, "give A007947(k)"),
    112758: smooth(5, "give A001221(k)"),
    112759: smooth(5, "give A001222(k)"),
    342950: smooth(7, "k%10<>0"),
}

# The 3-smooth numbers get above what a search can test, but A003586 has them
FORMULAS |= {
    62565: "prodprimes(A003586(n),p^(e%2))",
    86418: "sumprimes(A003586(n),p)",
}


# ---- others ----

def suborder(base, x):
    """The least m > 0 for which base^m is 1 or -1 modulo x, or 0 if there is none"""
    order = f"order({base},{x})"
    return f"if({x}<2,0,if(gcd({base},{x})>1,0,if({order}%2>0,{order},if(({base}^floor({order}/2)%({x})+1)%({x})=0,{order}/2,{order}))))"


FORMULAS |= {
    103489: suborder(3, "n"),
    103491: suborder(5, "n"),
    103492: suborder(6, "(2*n+1)"),
    103493: suborder(7, "n"),
    103495: suborder(9, "n"),
    103496: suborder(10, "(2*n+1)"),
    103497: suborder(11, "n"),
    103498: suborder(12, "(2*n+1)"),
}
# "Shifts left when Dirichlet convolution (DC:(b,b)->a) applied 3 times" squares it 3 times, so that is the 8th power
FORMULAS |= {144314 + times: f"shifted_by_dirichlet({2 ** times},1)" for times in range(2, 10)}
# "Shifts left when Dirichlet convolution with a (DC:(b,a)->c) applied twice" is the third power
FORMULAS |= {number: f"shifted_by_dirichlet({times + 1},1)" for number, times in {
    144817: 2, 144818: 4, 144819: 5, 144820: 6, 144821: 8, 144822: 9}.items()}
# "Shifts 2 places left under Dirichlet convolution"
FORMULAS |= {144364 + places: f"shifted_by_dirichlet(2{',1' * places})" for places in range(2, 10)}
