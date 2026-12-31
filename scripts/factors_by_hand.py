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

STRICT = "strictfactorizations(k,{x},1)"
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
    119239: "multiplicative_records((n^(k+1)-1)/((n-1)*n^k),n>2)",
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
    83207: ZUMKELLER,
    175582: f"{ZUMKELLER}; give A000203(k)/2",
    175591: f"{ZUMKELLER}; give A000203(k)/2-k",
    286652: f"numbers 1; {practical('unitary')}",
    287173: f"numbers 1; {NOT_SQUAREFREE}; {practical('unitary')}",
    290467: f"numbers 1; if ({UNITARY_SUM}-k)%2=0; if A001221(k)>1; "
            f"if divisorsets(j,k,({UNITARY_SUM}-k)/2,if(j<k,if(gcd(j,k/j)=1,j,0),0))>0",
    334898: f"numbers 1; {practical('biunitary')}",
    334901: f"numbers 1; {practical('infinitary')}",
    334902: f"numbers 1; {NOT_A_POWER_OF_2}; {practical('infinitary')}",
    335140: f"numbers 1; {NOT_SQUAREFREE}; if {UNITARY_SUM}>=2*k; if {proper_sets('unitary')}>0",
    335142: f"numbers 1; {zumkeller('nonunitary')}",
    335143: f"numbers 1; {zumkeller('nonunitary', '=2')}",
    335144: f"numbers 1; {zumkeller('nonunitary')}; record divisorsets(j,k,{SUMS['nonunitary']}/2,if(gcd(j,k/j)>1,j,0))",
    335197: f"numbers 1; {zumkeller('infinitary')}",
    335198: f"numbers 1; {NOT_A_POWER_OF_2}; {zumkeller('infinitary')}",
    335199: f"numbers 1; {zumkeller('infinitary', '=2')}",
    335201: f"numbers 1; {NOT_SQUAREFREE}; {zumkeller('unitary')}",
    335215: f"numbers 1; {zumkeller('biunitary')}",
    335217: f"numbers 1; {zumkeller('biunitary', '=2')}",
    335219: f"numbers 1; {zumkeller('exponential', '=2')}",
    335935: f"numbers 1; {NOT_A_POWER_OF_2}; if {INFINITARY_SUM}>=2*k; if {proper_sets('infinitary')}>0",
    339979: f"numbers 1; {zumkeller('coreful')}",
    339980: f"numbers 1; {zumkeller('coreful', '=2')}",
    339983: f"numbers 1; if {SUMS['coreful']}%2=0; if {SUMS['coreful']}>2*k; "
            f"{zumkeller('coreful', '=0')}",
    348527: f"numbers 1; {zumkeller('noninfinitary')}",
    365851: "numbers 1; if or(k=1,k%2=0); if A000203(k)>=2*k-1; if divisorsums(j,k,j)=1+A000203(k); give A000005(k)",
    # records
    55722: "numbers 1; record A001158(k)/k",
    65386: "numbers 1; record k-A000010(k); give k-A000010(k)",
    66050: "numbers 1; record A000203(k)/A000005(k)",
    240092: "numbers 1; record A000203(k)%k",
    329882: f"numbers 1; record (A000203(k)-{UNITARY_SUM})/k",
}
