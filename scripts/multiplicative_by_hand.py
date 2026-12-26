"""Formulas for a(p^e) that oeis_multiplicative.py can't read from the entries, because they are stated in other words or
only follow from the definition. For multiplicative.py, which only uses those that give every known term.

{A-number: (formula, where it comes from)}, or (coefficients, formula, where it comes from) if a(n) = f(c n + d) for a
multiplicative function f and the coefficients "c d". The language is that of src/native/multiplicative_formulas.cpp.
A formula can also use a sequence that has a formula of its own in the tables.
"""

# ---- parts of formulas ----


def over_bits(value, start=0):
    """The product of a value over the k for which 2^k is in the binary expansion of e"""
    return f"product(k,{start},log(e,2),({value} if bitand(e,2^k)!=0; 1))"


def over_digits(base, value):
    """The product of a value over the digits of e. In it, DIGIT is the digit at base^k."""
    return f"product(k,0,log(e,{base}),{value.replace('DIGIT', f'(floor(e/{base}^k)%{base})')})"


def infinitary(base):
    """The sum of the base-infinitary divisors, for the exponents of p with digits up to those of e"""
    return over_digits(base, f"(p^({base}^k*(DIGIT+1))-1)/(p^({base}^k)-1)")


def newform(at_prime, weight, bad=""):
    """a(p^e) = a(p) a(p^(e-1)) - p^(weight-1) a(p^(e-2)), but a(p)^e for the primes in bad"""
    power = "p" if weight == 2 else f"p^{weight - 1}"
    return f"coeff(1/(1-({at_prime})*x+({f'0 if p in {{{bad}}}; ' if bad else ''}{power})*x^2))"


def curve(coefficients, bad):
    return newform(f"curve({coefficients})", 2, bad)


def powers_mod(k):
    """The number of k-th powers mod p^e: 0, and p^(k i) times those among the units mod p^(e - k i)"""
    return f"1+sum(i,0,floor((e-1)/{k}),{unit_powers(k, f'(e-{k}*i)')})"


def unit_powers(k, exponent):
    """The number of k-th powers among the units mod p^exponent. They are a cyclic group for p > 2, and the product of
    a group of order 2 and a cyclic one for 2^3 and above."""
    odd = f"p^({exponent}-1)*(p-1)"
    return (f"({odd}/gcd({k},{odd}) if p>2; 1 if {exponent}=1; "
            f"2^({exponent}-1)/(gcd({k},2)*gcd({k},2^({exponent}-2))))")


def modules(discriminant):
    """The modules over the ring of integers of a quadratic field are sums of R/P^k. The primes above p have norms p and
    p, or p^2, or only p, so for each k there is a factor 1/((1 - x^k) (1 - (d|p) x^k))."""
    return f"coeff(1/product(k,1,e,(1-x^k)*(1-kronecker({discriminant},p)*x^k)))"


ODIOUS = "A000120({0})%2=1"  # an odd number of 1s in binary
EVIL = "A000120({0})%2=0"
SQUAREFREE = "A008683({0})!=0"
POWER_OF_2 = "{0}=2^valuation({0},2)"
MERSENNE = POWER_OF_2.format("(p+1)")
UNITARY = "e%k=0 and gcd(k,e/k)=1"  # k is a unitary divisor of e
# k is an infinitary divisor of e: for every prime i, the binary expansion of its exponent in k is a part of that in e
INFINITARY = ("e%k=0 and product(i,2,e,(bitand(valuation(k,i),valuation(e,i))=valuation(k,i) if A010051(i)=1; 1))=1")
ISIGMA = over_bits("1+p^(2^k)")  # the sum of the infinitary divisors of p^e
RAMANUJAN = "sum(k,0,e,A000594(p^k)*x^k)"
ALTERNATING_SUM = "sum(k,0,log(e,2),(2^k*(-1)^A000120(e%2^k) if bitand(e,2^k)!=0; 0))"
# e as a sum of x^k over GF(2), with x + 1 for x
BLUE_CODE = "sum(k,0,log(e,2),2^k*(sum(j,k,log(e,2),(bitand(e,2^j)!=0)*binomial(j,k))%2))"
PRIME_POWERS = "sum(k,1,log({0},2),primepi(root({0},k)))"  # how many there are up to a number
FERMI_DIRAC = "sum(i,0,log(max(1,log({0},2)),2),primepi(root({0},2^i)))"  # the same for p^(2^k)
FIBONACCI = "{1,2,3,5,8,13,21,34,55}"  # all that an exponent can be
SIGMA = "((p^(k+1)-1)/(p-1))"  # of p^k
LCM_OF_SIGMAS = "product(k,2,e+1,product(j,1,k,((p^j-1)^A008683(k/j) if k%j=0; 1)))"
GCD_WEIGHT = "(p-1 if {0}<e; p)"  # how many numbers up to p^e have the gcd p^m with p^e, divided by p^(e-m-1)

# The Gaussian prime above p = 1 mod 4 is x + iy. GAUSS_X is the number that cornacchia finds, and GAUSS_Y the other one
GAUSS_X, GAUSS_Y = "cornacchia(1,1)", "root(p-cornacchia(1,1)^2,2)"


def norm_of_sigma(x):
    """|1 + z + ... + z^e|^2 for z = x + iy with the norm p"""
    return f"(p^(e+1)+1-coeff((2*{x}-2*p*x)/(1-2*{x}*x+p*x^2)))/(p+1-2*{x})"


def norm_of_power_plus_1(x):
    """|z^e + 1|^2"""
    return f"(p^e+1+coeff((2-2*{x}*x)/(1-2*{x}*x+p*x^2)))"


def other_kind(change=0):
    """The prime that is at the same position among those that are 1 mod 4 as p is among those that are 3 mod 4, or the
    other way around. From 3 to 1 mod 4, the position changes by the given number, and back by the opposite."""
    return (f"(prime(primepi(p,1,4)-({change}),3,4) if p%4=1; prime(primepi(p,3,4)+{change},1,4))")


SWAPPED = f"(2 if p=2; {other_kind()})"  # A267099(p)
SHIFTED = f"(3 if p=2; {other_kind(0).replace('-(0),3,4', '+1,3,4')})"  # A332818(p)
ALTERNATING = "(prime(primepi(p)/2,3,4) if primepi(p)%2=0; p if p=2; prime((primepi(p)-1)/2,1,4))"  # A108548(p)
# m is the number of digits of e in the dual Zeckendorf representation, which has as many 1s as possible. The 0s are where
# the Zeckendorf representation of (the number with 1s only) - e has its 1s.
DUAL_LENGTH = "first(j,1,A000045(j+3)-2>=e)"
DUAL_ZECKENDORF = f"(2^{DUAL_LENGTH}-1-zeckendorf(A000045({DUAL_LENGTH}+3)-2-e))"
IDEMPOTENTS = "2+p^(2*e-1)*(p+1)"
# A354200(primepi(p)): 5 for 2, and the next prime after p that is the same mod 4
NEXT_SAME_MOD_4 = "(5 if p=2; nextprime(p,p%4,4))"  # in the 2 X 2 matrices mod p^e: 0, 1, and those of rank 1
# The next prime power p^(2^k), or the previous one, after q
IS_FERMI_DIRAC = f"A001221(j)=1 and {POWER_OF_2.format('A001222(j)')}"

DEFINITION = "the definition in its name"
FORMULA = "a formula in the entry, in other words"
EACH_CASE = "the cases in the entry, in another order"
PROGRAM = "the program in the entry"
TYPO = "the entry, with a misprint corrected: "
SERIES = "the Dirichlet or Lambert series in the entry"
CURVE = "the elliptic curve in the entry"
DEDEKIND = "the structure of modules over a Dedekind domain"
COUNTED = "counting by hand, with the lifts from p^e to p^(e+1)"
UNIT_GROUP = "the structure of the group of units mod p^e"
MODULE_DISCRIMINANTS = {38540: 40, 38541: -20} | dict(zip(range(352550, 352561), (5, 8, 12, 13, 17, 21, 24, 28, 29, 33, 37))) \
    | dict(zip(range(352561, 352568), (-3, -4, -7, -8, -11, -15, -19)))

# ---- the formulas ----

BY_HAND = {
    11262: ("p^(e-1) if e%2=0; p^(e+1)", FORMULA),
    30184: (curve("1,1,1,0,0", "3,5"), CURVE),
    30187: (curve("1,0,1,-1,0", "2,7"), CURVE),
    30199: ("1 if p=23; (1+(-1)^e)/2 if kronecker(-23,p)=-1; e+1 if cornacchia(4,23)>0; (e-1)%3-1",
            "a formula in the entry, with the theta series there for the number of zeros"),
    30201: ("0 if p=3; (-1)^e if p=7; ((-1)^(e/2) if e%2=0; 0) if p=2; (1+(-1)^e)/2 if p%7 in {3,5,6}; "
            "e+1 if root((p-cornacchia(1,7)^2)/7,2)%3=0; (e+1)*(-1)^e if cornacchia(1,7)%3=0; (-1)^(e/2) if e%2=0; 0",
            "the formula in A002655"),
    30207: (f"(-2)^e if p=2; (1+(-1)^e)/2*p^e if p%8 in {{5,7}}; {newform('4*cornacchia(1,2)^2-2*p', 3)}", FORMULA),
    30212: (f"(-4)^e if p=2; (1+(-1)^e)/2*p^(2*e) if p%4=3; "
            f"{newform('16*cornacchia(1,1)^4-16*cornacchia(1,1)^2*p+2*p^2', 5)}", FORMULA),
    31361: ("coeff(((1-4*x)*(1-2*x)/(1+x) if p=2; 1)*(1-x^2)*(1-p^2*x^2)/((1-p^2*x)*(1-p*x)^2*(1-x)))", SERIES),
    31364: ("5^e+5^(e-1) if p=5; (e+1)*p^e+2*e*p^(e-1)+(e-1)*p^(e-2) if p%5 in {1,4}; p^e+p^(e-2) if e%2=0; 0", EACH_CASE),
    31366: ("coeff(((1+x)*(1+p*x)/((1-p*x)*(1-p^2*x)))^2) if kronecker(5,p)=1; "
            "coeff((1+x^2)*(1+p^2*x^2)/((1-p^2*x^2)*(1-p^4*x^2))) if kronecker(5,p)=-1; "
            "coeff((1+x)*(1+p*x)/((1-p*x)*(1-p^2*x)))", "the Euler product in the PARI program of the entry"),
    34777: ("sum(k,0,e,A000594(p^k))", DEFINITION),
    34778: ("sum(k,0,e,A000594(p^k)*A000594(p^(e-k)))", DEFINITION),
    34779: (f"coeff({RAMANUJAN}^2/(1-x))", DEFINITION),
    36879: ("p^(p^e-1)", DEFINITION),
    38148: (over_digits(3, "(DIGIT+1)"), FORMULA),
    38538: ("coeff(1/product(i,1,e,product(j,1,root(floor(e/i),2),1-x^(i*j^2))))", SERIES),
    45771: ("1 if p=2; (e+1)*p^e+2*(1+(e*p-e-1)*p^e)/(p-1)^2", TYPO + "2^p for 2^e"),
    46530: ("1+sum(i,0,floor((e-1)/3),(p-1)*p^(e-3*i-1)/(3 if p=3 and 3*i+1<e or p%3=1; 1))", FORMULA),
    48767: ("A000040(e)^primepi(p)", DEFINITION),
    49417: (ISIGMA, FORMULA),
    49418: (infinitary(3), FORMULA),
    51712: ("1 -1", "(2^(e-3) if e>2; 1) if p=2; 3^(e-1) if p=3; p^e", FORMULA),
    52273: (powers_mod(4), UNIT_GROUP),
    52274: (powers_mod(5), UNIT_GROUP),
    52275: (powers_mod(6), UNIT_GROUP),
    53381: ("1 1", "8*floor((e+1)/4)+2^((e+1)%4)-1 if p=2; 1", TYPO + "8 times the quotient"),
    53723: ("1 1", "5^e if p=5; (p^(e+1)-1)/(p-1) if p%5 in {1,4}; (p^(e+1)+(-1)^e)/(p+1)", FORMULA),
    54496: ("p^(e^2)", DEFINITION),
    55975: ("2^e if p=2; (-1)^((p^e-1)/2)", FORMULA),
    58067: ("p^(p*sum(k,1,e,max(0,k-sum(j,1,log(max(1,e-k),p),floor((e-k)/p^j)))))", FORMULA),
    60457: ("(10 if e=1; 9*11^(e-1)) if p=11; p^(e-1)*(p-curve(0,-1,1,0,0))", COUNTED),
    61200: ("binomial(e+4,4)", DEFINITION),
    61350: ("product(k,0,e-1,p^e-p^k)", FORMULA),
    61898: ("(nextprime(p) if primepi(p)%2=1; prevprime(p))^e", DEFINITION),
    62775: ("2^(3*(e+1)/2-1)*(2^((e+1)/2)-1) if p=2 and e%2=1; 2^(3*e/2)*(2^(e/2+1)-1) if p=2; "
            "p^(3*(e+1)/2-2)*(p^((e+1)/2)+p^((e-1)/2)-1) if e%2=1; p^(3*e/2-1)*(p^(e/2+1)+p^(e/2)-1)", FORMULA),
    64084: ("2^(p^e)-1", FORMULA),
    64558: ("at((primepi(p)+1)^e,(primepi(p)+1)^e)", "its name, and that A064553(prime(i)) = i + 1"),
    65099: (f"121^e if p=11; {newform('cornacchia(4,11)^4-4*p*cornacchia(4,11)^2+2*p^2', 5)} if kronecker(p,11)=1; "
            "(1+(-1)^e)/2*p^(2*e)", FORMULA),
    65103: ("sum(k,0,e,kronecker(p,11)^k*p^(4*(e-k)))", FORMULA),
    65338: ("(p%4)^e", DEFINITION),
    65371: ("(p-primepi(p))^e", DEFINITION),
    65372: ("A065371(A065371(p^e))", DEFINITION),
    66907: ("coeff(((1+x+14*x^2+80*x^3)/(1+5*x) if p=2; 1)*(1-p*x)/((1-x)*(1-p^2*x))*(1+2*p*x+x))", SERIES),
    69177: ("2^(e-1) if p=2; 2^valuation(p-1,2)", FORMULA),
    69256: ("2^(4*e-3) if p=2; 2^valuation((p-1)*(p^2-1),2)", FORMULA),
    69739: ("A000108(e)", FORMULA),
    69934: (LCM_OF_SIGMAS, FORMULA),
    70563: ("A000594(p^e)%3!=0", DEFINITION),
    71975: ("p^((e+1)/2) if e%2=1; 1", DEFINITION),
    72963: ("(p if p>2 and (A010051(p-2)=1 or A010051(p+2)=1); 1)^e", FORMULA),
    74847: (infinitary(4), FORMULA),
    74848: (over_digits(4, "(DIGIT+1)"), FORMULA),
    78473: ("(5^(e+1)-1)/4 if p=5; sum(k,0,e,(k+1)*(e-k+1)*p^k) if p%5 in {1,4}; (p^(e+2)-1)/(p^2-1) if e%2=0; 0", FORMULA),
    79707: ("2^e if p=2; prevprime(p)^e", DEFINITION),
    81210: (f"last(k,p^e,{SQUAREFREE.format('k')})", DEFINITION),
    82388: ("coeff((1-2*x)/(1-4*x+2*x^2)) if p=2; 1", FORMULA),
    83346: ("1 if e%p=0; p", FORMULA),
    85310: (powers_mod(7), UNIT_GROUP),
    85311: (powers_mod(8), UNIT_GROUP),
    85312: (powers_mod(9), UNIT_GROUP),
    85313: (powers_mod(10), UNIT_GROUP),
    85314: (powers_mod(11), UNIT_GROUP),
    86299: ("1 if p<=7; 0", FORMULA),
    87412: ("(3 if e=1; 2*3^e) if p=3; p^e if p%3=2; "
            "p^(e-1)*(p-2+(cornacchia(4,27) if cornacchia(4,27)%3=1; -cornacchia(4,27)))",
            "counting by hand, with the number of points of x^3+y^3=z^3 that Gauss found"),
    87784: ("4^e*(1 if e=1; 3/2) if p=2; p^(2*e)*(1+kronecker(-4,p)/p)", FORMULA),
    87785: ("(4 if e=1; 3*4^(e-1)) if p=2; p^(2*e-1)*(p+kronecker(-4,p))+1+kronecker(-4,p)", COUNTED),
    87786: ("p^(2*floor(2*e/3))+sum(i,0,floor((e-1)/3),(3 if p=3 and 3*i+1<e or p%3=1; 1)*(p-1)*p^(e+i-1))", FORMULA),
    88965: ("(2^e if e<=2; 2^(e+1)) if p=2; p^(e-1)*(p-kronecker(-2,p))", FORMULA),
    89002: ("(2^e if e<=2; 0) if p=2; p^(e-1)*(p-kronecker(-2,p))", FORMULA),
    90884: ("1 if p=2; prevprime(p)^((primepi(p)-1)*e)", DEFINITION),
    91338: ("kronecker(3,p)^e", DEFINITION),
    91732: (over_bits("p^(2^k)-1"), FORMULA),
    96018: ("2^(3*e) if p=2; p^(2*e-1)*(p^(e+1)+p^e-1) if p%4=1; p^(3*e)+(p-1)*p^(2*e-1)*(1-p^e)/(1+p) if e%2=0; "
            "p^(3*e)-(p-1)*p^(2*e-1)*(1+p^e)/(1+p)", FORMULA),
    97621: (f"1+{PRIME_POWERS.format('(p^e)')}", DEFINITION),
    97863: (infinitary(5), DEFINITION),
    98513: ("(2 if e=1; 2^(e-1)) if p=2; (32 if e=1; 31^e) if p=31; p^(e-1)*(p-curve(0,0,0,1,1))",
            "a formula in the entry, but for p = 31, where the curve has a singular point that can't be lifted"),
    99893: ("2^(e+1)-1 if p=2; 0", FORMULA),
    102440: ("(p if p<=3; last(k,p,A001222(k)=2))^e", DEFINITION),
    102441: ("A102440(A102440(p^e))", DEFINITION),
    102443: ("(p if p<=3; a(last(k,p,A001222(k)=2)))^e", DEFINITION),
    103224: (f"2^(2*e-1) if p=2; (p-1)^2*p^(2*e-2) if p%4=3; (p+1-2*{GAUSS_X})*(p+1-2*{GAUSS_Y})*p^(2*e-2)", DEFINITION),
    103230: ("2^(2*e+1)+1-2^(e+1)*(1 if e%4 in {0,3}; -1) if p=2; ((p^(e+1)-1)/(p-1))^2 if p%4=3; "
             f"{norm_of_sigma(GAUSS_X)}*{norm_of_sigma(GAUSS_Y)}", DEFINITION),
    103440: ("sum(k,0,e,(kronecker(-3,p)*p^2)^k)", FORMULA),
    104404: ("A000041(e)+(p=2 and e>=3)", "a formula in the entry, and that the Hamiltonian 2-groups are Q_8 x C_2^k"),
    106402: ("(p^(2*e+2)-kronecker(-3,p)^(e+1))/(p^2-kronecker(-3,p))", FORMULA),
    107331: ("sum(k,0,floor(e/2),p^k)+root(p*sum(k,1,floor((e+1)/2),p^(k-1))^2,2)", FORMULA),
    108548: (f"{ALTERNATING}^e", FORMULA),
    109091: ("sum(k,0,e,(kronecker(p,5)*p)^k)", SERIES),
    110712: ("sum(k,0,e,kronecker(p,5)^k*(-1)^(p^(e-k)+1)*p^(e-k))", SERIES),
    111580: ("(-2)^e if p=2; sum(k,0,e,(kronecker(p,5)*p)^k)", SERIES),
    112622: ("e^e", DEFINITION),
    112624: ("A000142(e)", DEFINITION),
    113261: ("sum(k,0,e,p^(2*k)*kronecker(-3,p)^k*(-1)^(p^e-p^k))", SERIES),
    113421: ("(-2)^e if p=2; (-1)^e if p=3; ((p*kronecker(-3,p))^(e+1)-kronecker(-4,p)^(e+1))/(p*kronecker(-3,p)-kronecker(-4,p))",
             FORMULA),
    115672: (curve("0,1,1,-1,0", "5,7"), CURVE),
    116912: ("(p+4 if p%6=1; p-4 if p%6=5; p)^e", DEFINITION),
    117997: ("coeff((1-x)/(1-3*x)) if p=3; -1 if e=1; 0", SERIES),
    118541: ("product(j,0,log(p,10),floor(p/10^j)%10)^e", DEFINITION),
    120635: ("first(k,p^e+1,A001221(k)=1)", DEFINITION),
    120636: ("1 if p^e=2; last(k,p^e-1,k=1 or A001221(k)=1)", DEFINITION),
    122373: ("4^e if p=2; 9^e if p=3; (p^(2*e+2)-kronecker(-3,p)^(e+1))/(p^2-kronecker(-3,p))", FORMULA),
    122698: ("A000108(e-1) if p=2; 0", FORMULA),
    122777: (curve("1,0,1,1,2", "2,3,5"), CURVE),
    128263: (curve("1,-1,1,-1,0", "17"), CURVE),
    128382: (f"coeff({RAMANUJAN}/(1-x)^24)", DEFINITION),
    128391: (f"coeff({RAMANUJAN}*((1-x)/(1-p*x))^24)", FORMULA),
    128392: (f"coeff({RAMANUJAN}/(1-p*x)^12)", FORMULA),
    129522: (f"(-11)^e if p=11; {newform('cornacchia(4,11)^2-2*p', 3)} if kronecker(p,11)=1; (1+(-1)^e)/2*p^e", FORMULA),
    129667: ("coeff(product(k,1,e,1-x^k))", FORMULA),
    138507: ("-(-1)^(p^e)*sum(k,0,e,(kronecker(p,5)*p)^k)", SERIES),
    138661: (f"(-1331)^e if p=11; {newform('cornacchia(4,11)^6-6*p*cornacchia(4,11)^4+9*p^2*cornacchia(4,11)^2-2*p^3', 7)}"
             " if kronecker(p,11)=1; (1+(-1)^e)/2*p^(3*e)", FORMULA),
    138806: ("(0 if e=1; 3) if p=3; e+1 if p%3=1; (1+(-1)^e)/2", "a formula in the entry, and that a(3n+2) = a(4n+2) = 0"),
    140686: (curve("1,-1,0,-2,-1", "7"), CURVE),
    147848: ("2 if p>2 or e=1; 4 if e=2; 6", FORMULA),
    151764: ("at(A004086(p)^e,A004086(p)^e)", DEFINITION),
    153038: ("product(k,1,e,1-p^k)", FORMULA),
    154282: ("(-1)^(e/2) if p=2 and e%2=0; 0", FORMULA),
    155919: ("2^e-sum(k,0,floor((e-3)/2),2^(e-2*k-3)) if p=2; p^e",
             "its name: only the numbers 4^k (8 j + 7) aren't the sum of three squares"),
    160102: (over_bits(f"A000040({FERMI_DIRAC.format('(p^(2^k))')})"), FORMULA),
    162742: ("sum(j,0,log(p,2),2^(log(p,2)-j)*(floor(p/2^j)%2))^e", DEFINITION),
    166234: ("A008683(e)", FORMULA),
    170817: ("p if p%4=1; 1", DEFINITION),
    170824: ("p if p%6=1; 1", DEFINITION),
    181104: (f"coeff(1/{RAMANUJAN})", DEFINITION),
    181351: ("5^e if p=2; 2^e if p=5; p^e", DEFINITION),
    182158: ("0 if p=2; (e=1) if p=3; p^(e-1)*(p-kronecker(-4,p))", COUNTED),
    184997: ("(1 if e=1; 2^(e-2)) if p=2; p^(e-1)*(p-2)", "the two conditions in the entry"),
    187096: (curve("0,1,1,1,0", "19"), CURVE),
    187846: (curve("1,0,0,1,0", "3,7"), CURVE),
    189022: ("1 if e<3; -1 if e=3; 0", DEFINITION),
    189023: ("1 if e<4; -1 if e=4; 0", DEFINITION),
    190125: ("(p^e)^(p^e)", DEFINITION),
    192006: ("sum(k,0,e,kronecker(-14,p)^k)", DEFINITION),
    197774: ("(-1)^root(e,2) if root(e,2)^2=e; 0", DEFINITION),
    206497: ("A000142(e)*a(primepi(p))^e", FORMULA),
    209613: ("(-1)^e if p=2; (-3)^e if p=3; (-1)^(e*(p%12>6))*(p^(e+1)-kronecker(3,p)^(e+1))/(p-kronecker(3,p))", FORMULA),
    226756: (IDEMPOTENTS, COUNTED),
    227324: ("(nextprime(p) if primepi(p)%2=1; prevprime(p))^(e+1 if e%2=1; e-1)", DEFINITION),
    227553: ("(4 if e=1; 2^(2*e-1)) if p=2; p^(2*e-1)*(p+kronecker(-4,p))", COUNTED),
    227628: (f"2 if p=2; {IDEMPOTENTS}", COUNTED),
    227867: (f"(8 if e=1; 32) if p=2; {IDEMPOTENTS}", COUNTED),
    228849: (powers_mod(12), UNIT_GROUP),
    229179: ("(4 if e=1; 8 if e=2; 0) if p=2; p^(2*e-1)*(p+1)", FORMULA),
    234743: ("A235199(A234840(p^e))", DEFINITION),
    234744: ("A234840(A235199(p^e))", DEFINITION),
    234840: ("3^e if p=2; 2^e if p=3; A000040(a(primepi(p)+1)-1)^e", DEFINITION),
    235027: ("2^e if p=2; sum(j,0,log(p,2),2^(log(p,2)-j)*(floor(p/2^j)%2))^e", DEFINITION),
    235199: ("p^e if p<=3; (12-p)^e if p<=7; A000040(a(primepi(p)))^e", DEFINITION),
    235200: ("2^e if p=2; (8-p)^e if p<=5; A000040(a(primepi(p)-1)+1)^e", DEFINITION),
    235201: ("3^floor(e/2)*2^(e%2) if p=2; 4^e if p=3; A000040(a(primepi(p)))^e", DEFINITION),
    235384: ("(2 if e=1; 6 if e=2; 4+2^(e-1)+2^e) if p=2; p^e+1", FORMULA),
    235487: ("7^floor(e/3)*2^(e%3) if p=2; 8^e if p=7; A000040(a(primepi(p)))^e", DEFINITION),
    235489: ("9^floor(e/3)*2^(e%3) if p=2; 8^floor(e/2)*3^(e%2) if p=3; A000040(a(primepi(p)))^e", DEFINITION),
    236553: (f"(8 if e=1; 64 if e=2; 32+4^(e+1)) if p=2; {IDEMPOTENTS}", COUNTED),
    241405: ("sum(k,0,e,(p^k if (e+1)%(k+1)=0; 0))", DEFINITION),
    244342: ("A000010(p^e)*(2*e+1 if p>2; 2 if e=1; 4*(e-1))", "its name, and the formula in A092089"),
    246269: ("(nextprime(p)%4)^e", DEFINITION),
    247067: (f"(-64)^e if p=2; (1+(-1)^e)/2*p^(6*e) if p%4=3; "
             f"{newform('(16*cornacchia(1,1)^4-16*cornacchia(1,1)^2*p+2*p^2)^3-3*p^4*(16*cornacchia(1,1)^4-16*cornacchia(1,1)^2*p+2*p^2)', 13)}",
             FORMULA),
    247198: (curve("1,0,1,0,0", "2,13"), CURVE),
    247516: ("(e+1)^4-2*e^4+(e-1)^4", FORMULA),
    247517: ("(e+1)^5-2*e^5+(e-1)^5", FORMULA),
    249688: ("A000594(p^e)^2", DEFINITION),
    251913: (curve("1,2,-2,0,0", "2,13"), CURVE),
    253139: ("A003418(e+1)", DEFINITION),
    255308: ("a(e)+1 if p=2; 0", FORMULA),
    256678: (curve("1,0,0,-3,1", "2,17"), CURVE),
    256688: ("numerator(coeff((1-x)^(-1/3)))", DEFINITION),
    256689: ("denominator(coeff((1-x)^(-1/3)))", DEFINITION),
    256690: ("numerator(coeff((1-x)^(-1/4)))", DEFINITION),
    256691: ("denominator(coeff((1-x)^(-1/4)))", DEFINITION),
    256692: ("numerator(coeff((1-x)^(-1/5)))", DEFINITION),
    256693: ("denominator(coeff((1-x)^(-1/5)))", DEFINITION),
    257098: ("numerator(coeff((1-x)^(1/2)))", DEFINITION),
    257099: ("numerator(coeff((1-x)^(1/3)))", DEFINITION),
    257100: ("numerator(coeff((1-x)^(1/4)))", DEFINITION),
    257101: ("numerator(coeff((1-x)^(1/5)))", DEFINITION),
    258260: ("(2 if e=1; 0) if p=2; (-1 if e=1; 4*(-1)^e) if p=3; kronecker(-4,p)^e", TYPO + "a(2) is 2"),
    261928: ("2^(e-1)*(A000224(2^e)+2^(e-1)) if p=2; p^e*A000224(p^e)", COUNTED),
    262401: ("last(k,9,product(j,0,log(p,10),floor(p/10^j)%10!=k)=0)^e", DEFINITION),
    263320: ("1+2^(2*e-1) if p=2; 1-p^(2*e-2)+p^(2*e) if p%4=3; 1-2*p^(e-1)+2*p^e+p^(2*e-2)-2*p^(2*e-1)+p^(2*e)", FORMULA),
    265390: ("sum(k,1,e+1,1/k)*A003418(e+1)", FORMULA),
    265399: ("p^e if p<=3; (a(prevprime(p))*a(prevprime(prevprime(p))))^e", FORMULA),
    265708: (f"sum(k,0,e,1/{SIGMA})*{LCM_OF_SIGMAS}", FORMULA),
    266288: ("(p^(4*e+4)-kronecker(-3,p)^(e+1))/(p^4-kronecker(-3,p))", FORMULA),
    267099: (f"{SWAPPED}^e", DEFINITION),
    268385: (f"p^{BLUE_CODE}", FORMULA),
    270418: (f"p^max(0,{ALTERNATING_SUM})", FORMULA),
    270419: (f"p^max(0,-{ALTERNATING_SUM})", FORMULA),
    270436: ("p^bitxor(e,2*(e-2^valuation(e,2)))", FORMULA),
    270437: ("p^bitxor(e,2*e)", DEFINITION),
    271231: (curve("0,1,0,1,0", "2,3"), CURVE),
    272295: ("2 1", "(0 if p=2; (p+1)/2 if p%4=1; (1-p)/2)^e", DEFINITION),
    276270: ("(2 if e=1; 2^(e-1)) if p=2; (3 if e=1; 5*3^(e-1)) if p=3; p^(e-1)*(p-curve(0,0,0,0,-1))", COUNTED),
    276391: ("(2^(2*e+1)+1)/3 if p=2; 1", FORMULA),
    276491: (curve("0,1,0,4,4", "2,5"), CURVE + ", which is in A030205"),
    276847: (curve("0,-1,0,-4,4", "2,3"), CURVE + ", which is in A030188"),
    278085: ("(e=1) if p=2; p^(e-1)*(p-kronecker(-3,p))", FORMULA),
    279371: ("A006571(p^e) if p>2; A006571(2^e)+4*A006571(2^(e-1))+(8*A006571(2^(e-2)) if e>=2; 0)",
             "its name: F(q) is the series of A006571"),
    279510: ("nextprime(p)^a(e)", DEFINITION),
    284059: ("(e=1) if p=2; 0 if p%4=1; 2", FORMULA),
    287620: ("p if e=1; a(e)", FORMULA),
    289460: ("p^(e-1)*(p-2-kronecker(-3,p))", "its name: x^2+x+1 has 1 + (-3|p) roots mod p"),
    289835: ("2 -1", "p^(e-1)*(p-2-kronecker(-4,p))", "its name: x^2+1 has 1 + (-4|p) roots mod p"),
    290309: ("p^(e-1)*(p-5 if p%5=1; p-2 if p=5; p-1)", "its name: Phi_5 has 4 roots mod p, or 1, or none"),
    290323: ("(2 if e=1; 5^(e/3) if e%3=0; 3*5^((e-2)/3) if e%3=2; 9*5^((e-4)/3)) if p=2; ((p+1)/2)^e", FORMULA),
    293443: (f"A019565({BLUE_CODE})", DEFINITION),
    293482: (unit_powers(5, "e"), UNIT_GROUP),
    293483: (unit_powers(6, "e"), UNIT_GROUP),
    293484: (unit_powers(7, "e"), UNIT_GROUP),
    294705: ("p^(11*e-7)*(p-1)*(p^2-1)*(p^4-1)", FORMULA),
    294931: ("A019565(sum(k,0,log(e,3),2^k*(floor(e/3^k)%3=1)))", DEFINITION),
    294932: ("A019565(sum(k,0,log(e,3),2^k*(floor(e/3^k)%3=2)))", DEFINITION),
    297002: ("A000040(2*primepi(p))^e", DEFINITION),
    300382: ("coeff((1+4*x^2)/(1-4*x^2)) if p=2; coeff((1+x)^2/(1-p*x)^2) if kronecker(5,p)=1; "
             "coeff((1+x^2)/(1-p^2*x^2)) if kronecker(5,p)=-1; coeff((1+x)/(1-p*x))",
             "the Dirichlet series that the Maple program in the entry puts together"),
    300840: (over_bits(f"last(j,p^(2^k)-1,j=1 or {IS_FERMI_DIRAC})"), DEFINITION),
    300841: (over_bits(f"first(j,p^(2^k)+1,{IS_FERMI_DIRAC})"), DEFINITION),
    301315: ("A000040(p)^a(e)", DEFINITION),
    304906: ("(-1)^(p+1)*(p^(3*floor((e+3)/3))-1)/(p^3-1)+(2^(e+1) if p=2 and e%3=0; 0)", FORMULA),
    305829: (over_bits(FERMI_DIRAC.format("(p^(2^k))")), DEFINITION),
    306916: ("A000040(e)^p", DEFINITION),
    307425: ("1 if e=1; -1 if e in {3,4}; 0", FORMULA),
    307848: (f"sum(k,1,e,{INFINITARY})", FORMULA),
    308993: ("1 if e=1; p^a(e)", DEFINITION),
    309002: ("p^2 if e=1; p^a(e)", DEFINITION),
    317934: ("2^(e-A000120(e))", DEFINITION),
    318316: ("2^A002487(2*e-1)", FORMULA),
    318465: ("2^A000120(zeckendorf(e))", FORMULA),
    318469: ("A019565(zeckendorf(e))", DEFINITION),
    318669: ("numerator(coeff((1+sum(k,1,e,prevprime(p)*p^(k-1)*x^k))^(1/2)))", "its name, and that of A065769"),
    319445: ("2*3^(2*e-1) if p=3; (p-1)^2*p^(2*e-2) if p%3=1; (p^2-1)*p^(2*e-2)", FORMULA),
    319521: ("(A000040((primepi(p)+1)/2) if primepi(p)%2=1; 1)^e", DEFINITION),
    319522: ("(A000040(primepi(p)/2) if primepi(p)%2=0; 1)^e", DEFINITION),
    319525: ("A000040(2*primepi(p)-1)^e", DEFINITION),
    321167: ("A047994(e)", DEFINITION),
    324108: ("A000203(A005940(p^e))", DEFINITION),
    325988: ("-sum(j,0,e-1,a(p^j)*coeff(x^j*product(k,1,j+1,1-x^k)))", "the generating function of A126796, the exponents"),
    326043: ("floor((e-1+(p^(e+1)-1)/(p-1))/e)", DEFINITION),
    326304: ("a(p-1)^e+1", DEFINITION),
    327268: ("(1 if e=1; 3*2^(2*e-3)) if p=2; -(p+1) if e=1; p if e=2; 0", FORMULA),
    327790: ("(1 if e<=3; 2^(e-3)) if p=2; A000010(A000010(p^e))", UNIT_GROUP),
    328617: ("p^e if e%p=0; p^(p*floor(e/p)+first(k,1,(e*k)%p=1))", DEFINITION),
    328618: ("p^e if p=2; p^(p*floor(e/p)+(2*e)%p)", DEFINITION),
    328619: ("p^e if p=2; p^(p*floor(e/p)+(e*(p+1)/2)%p)", "its name: (p+1)/2 is the inverse of 2 mod p"),
    328667: ("(2^(2*e+1)+7)/3 if p=2; (p^(2*e+2)-1)/(p^2-1)", FORMULA),
    328880: ("a(primepi(p))+1", DEFINITION),
    329812: ("A000142(p)*((p-1)^p*p^(p+sum(i,3,e,first(j,1,sum(k,1,log(j,p),floor(j/p^k))>=i))) if e>1; 1)", FORMULA),
    331107: ("product(k,0,e,(p^A000045(k+2)+1 if bitand(zeckendorf(e),2^k)!=0; 1))", FORMULA),
    331109: (f"2^A000120({DUAL_ZECKENDORF})", FORMULA),
    331110: (f"product(k,0,{DUAL_LENGTH},(p^A000045(k+2)+1 if bitand({DUAL_ZECKENDORF},2^k)!=0; 1))", FORMULA),
    332332: (curve("1,1,0,-11,0", "3,11"), CURVE),
    332474: ("((2^e+1)^2 if e%4=0; 4^e+1 if e%2=1; (2^e-1)^2) if p=2; (p^e+1)^2 if p%4=3; "
             f"{norm_of_power_plus_1(GAUSS_X)}*{norm_of_power_plus_1(GAUSS_Y)}", DEFINITION),
    332818: (f"{SHIFTED}^e", FORMULA),
    332819: ("(1 if p=2; 2 if p=3; prime(primepi(p,1,4),3,4) if p%4=1; prime(primepi(p,3,4)-1,1,4))^e", FORMULA),
    333235: (PRIME_POWERS.format("(p^e)"), DEFINITION),
    333267: ("a(primepi(p))*e", DEFINITION),
    337471: ("product(k,2,primepi(p)+1,A000040(k))^e", FORMULA),
    338224: (f"A000040({PRIME_POWERS.format('(p^e)')})", DEFINITION),
    341090: ("(A004086(p) if A010051(A004086(p))=1; p)^e", DEFINITION),
    344133: ("sum(i,0,e,sum(j,0,e,sum(k,0,e,p^(i+j+k-min(i,min(j,k))))))", DEFINITION),
    344134: ("sum(i,0,e,sum(j,0,e,sum(k,0,e,p^max(i,max(j,k)))))", DEFINITION),
    344135: ("sum(i,0,e,sum(j,0,e,sum(k,0,e,p^(i+j+k-max(i,max(j,k))))))", DEFINITION),
    348746: ("nextprime(p)^e if p<=3; nextprime(p,1,4)^e if p%4=1; p^e", DEFINITION),
    348747: ("prevprime(p)^e if p<=5; prevprime(p,1,4)^e if p%4=1; p^e", DEFINITION),
    349025: (f"sum(k,1,e,(p^(e-k) if {UNITARY}; 0))", DEFINITION),
    349343: ("0 if p=2 or e>1; -p", FORMULA),
    349442: ("coeff(1/((1-p*x)*sum(k,0,e,A057521(p^k)*x^k)))", DEFINITION),
    349625: ("coeff(1/((1-p*x)*sum(k,0,e,A326042(p^k)*x^k)))", DEFINITION),
    349867: ("(1 if e<4; 2^(e-1)) if p=2; A000010(p-1) if e=1; A000010(p-1)*(p-1)*p^(e-2)", PROGRAM),
    351462: ("a(p^e-1)+2", DEFINITION),
    351463: ("a(p^e-1)-2", DEFINITION),
    351475: ("primepi(p)^2+e^2", DEFINITION),
    351517: ("p^(primepi(p)%2)", DEFINITION),
    351518: ("p^((primepi(p)+1)%2)", DEFINITION),
    353151: (f"(p^(e+1)-1)/(p-1) if p%4=3; {norm_of_sigma('1')} if p=2; {norm_of_sigma(f'max({GAUSS_X},{GAUSS_Y})')}",
             DEFINITION),
    353394: ("at(primepi(p),A000040(e))^e", "its name, and that A181819(p^e) = prime(e)"),
    353397: ("A000040(2^primepi(p))^e", DEFINITION),
    353457: ("1 if primepi(p)%2=0; -1 if e=1; 0", FORMULA),
    353458: ("1 if primepi(p)%2=1; -1 if e=1; 0", FORMULA),
    353815: ("(e%3!=2) if p%3=1; 1 if p=3; (e%2=0)", FORMULA),
    353816: ("0 if p%3=2 and e%2=1; 1", FORMULA),
    354088: ("A348747(A000203(A348746(p^e)))", DEFINITION),
    354089: ("A000203(A348746(p^e))", DEFINITION),
    354091: ("(nextprime(p,2,3) if p%3=2; p)^e", DEFINITION),
    354092: ("(prevprime(p,2,3) if p%3=2; p)^e", DEFINITION),
    354093: ("A000203(A354091(p^e))", DEFINITION),
    354094: ("A000010(A354091(p^e))", DEFINITION),
    354096: ("A354092(A000203(A354091(p^e)))", DEFINITION),
    354102: (f"({SWAPPED}-1)*{SWAPPED}^(e-1)", FORMULA),
    354103: (f"({SWAPPED}^(e+1)-1)/({SWAPPED}-1)", DEFINITION),
    354104: (f"1-{SWAPPED}", FORMULA),
    354202: (f"{NEXT_SAME_MOD_4}^e", "its name, and the definition of A354200"),
    354203: ("1 if p<=3; 2^e if p=5; prevprime(p,p%4,4)^e", "its name, and the definition of A354201"),
    354204: (f"({NEXT_SAME_MOD_4}-1)*{NEXT_SAME_MOD_4}^(e-1)", FORMULA),
    354205: (f"({NEXT_SAME_MOD_4}^(e+1)-1)/({NEXT_SAME_MOD_4}-1)", FORMULA),
    354206: (f"A354203(({NEXT_SAME_MOD_4}^(e+1)-1)/({NEXT_SAME_MOD_4}-1))", FORMULA),
    354349: ("coeff(1/(1+sum(k,1,e,A000040(k)*x^k)))", DEFINITION),
    357872: ("(3*2^(e-1) if p=2; 2*3^(e-1) if p=3; p^e) if e%2=1; p^e", FORMULA),
    357975: ("1 if p=2; A000040(floor(primepi(p)/2))^e", DEFINITION),
    357977: ("A000040(A000041(primepi(p)))^e", DEFINITION),
    357978: ("A000040(A000009(primepi(p)))^e", DEFINITION),
    357979: ("A000040(A357977(primepi(p)))^e", DEFINITION),
    357980: ("1 if p=2; A000040(primepi(primepi(p)))^e", DEFINITION),
    357982: ("A000009(primepi(p))^e", DEFINITION),
    357983: ("A000040(A064988(primepi(p)))^e", DEFINITION),
    357984: ("primepi(primepi(p))^e", DEFINITION),
    358223: ("1+sum(k,1,e,A000040(k))", FORMULA),
    359411: ("sum(k,1,e,(e%k=0 and bitand(k,e)=k))", DEFINITION),
    359552: ("e%p=0", DEFINITION),
    359581: ("(1 if p=2; -a(p-1))^e", "its name, and that A329697(p) = A329697(p-1) + 1"),
    360158: ("e%2 if p=2; 2-e%2", FORMULA),
    360325: ("p^e if A010051(primepi(p))=1; 1", FORMULA),
    360326: ("e+1 if A010051(primepi(p))=1; 1", FORMULA),
    360327: ("(p^(e+1)-1)/(p-1) if A010051(primepi(p))=1; 1", FORMULA),
    360329: ("1 if A010051(primepi(p))=1; p^e", FORMULA),
    360330: ("1 if A010051(primepi(p))=1; e+1", FORMULA),
    360331: ("1 if A010051(primepi(p))=1; (p^(e+1)-1)/(p-1)", FORMULA),
    360722: (f"{ISIGMA}-(p if e%2=1; 0)", FORMULA),
    361063: ("sum(k,1,e,(k^2 if e%k=0; 0))", DEFINITION),
    361064: ("sum(k,1,e,(k^3 if e%k=0; 0))", DEFINITION),
    361175: (f"sum(k,1,e,(p^k if {INFINITARY}; 0))", FORMULA),
    361810: ("sum(k,1,e,(p^k if e%k=0 and bitand(k,e)=k; 0))", FORMULA),
    362852: ("A000005(e)-(e%2=0)", FORMULA),
    363331: (f"{ISIGMA}-1", FORMULA),
    364771: ("p^(10*e-6)*(p^2-1)*(p^4-1)", FORMULA),
    364782: ("p^(22*e-13)*(p-1)*(p^2-1)*(p^4-1)*(p^6-1)", FORMULA),
    364783: ("p^(21*e-12)*(p^2-1)*(p^4-1)*(p^6-1)", FORMULA),
    364925: ("(1 if e=1; 2 if e=2; 2*A000040(e-2)) if p=2; A000040(valuation(p-1,2))", FORMULA),
    365173: ("floor((e+5)/4)+floor((e+6)/4)", FORMULA),
    365174: ("1+p^e+((p^(e+1)-p)/(p^2-1) if e%2=0; "
             "(1+p^(2*floor(e/4)+1))*(p^(2*floor((e+1)/4)+1)-p)/(p^2-1))", FORMULA),
    365634: ("1+(e=p)", FORMULA),
    365680: ("1+sum(k,1,e,A008683(k)^2)", FORMULA),
    365683: (f"p^last(k,e,{SQUAREFREE.format('k')})", DEFINITION),
    365684: (f"p^first(k,e,{SQUAREFREE.format('k')})", DEFINITION),
    365685: (f"p^(first(k,e,{SQUAREFREE.format('k')})-e)", DEFINITION),
    366244: ("p^sum(k,0,log(e,4),bitand(e,4^k))", FORMULA),
    366245: ("p^sum(k,0,log(e,4),bitand(e,2*4^k))", FORMULA),
    366308: ("2^sum(k,0,log(e,4),bitand(e,4^k)!=0)", FORMULA),
    366309: ("2^sum(k,0,log(e,4),bitand(e,2*4^k)!=0)", FORMULA),
    366643: ("1 if p in {2,3,5,149}; e+1", "its formula, with the terms of A366642 below 10^98: 2, 3, 5 and 149"),
    366889: ("coeff(1/sum(k,0,e,2^valuation(A000203(p^k),2)*x^k))", DEFINITION),
    366901: (f"1+sum(k,1,e,{ODIOUS.format('k')})", DEFINITION),
    366902: (f"sum(k,0,e,{EVIL.format('k')})", DEFINITION),
    366903: (f"1+sum(k,1,e,(p^k if {ODIOUS.format('k')}; 0))", FORMULA),
    366904: (f"1+sum(k,1,e,(p^k if {EVIL.format('k')}; 0))", FORMULA),
    366905: (f"p^last(k,e,{ODIOUS.format('k')})", FORMULA),
    366906: (f"p^last(k,e,{EVIL.format('k')})", FORMULA),
    366990: ("1+sum(k,2,e,(p^k if A010051(k)=1; 0))", FORMULA),
    366992: ("1+p+sum(k,2,e,(p^k if A010051(k)=1; 0))", FORMULA),
    367513: (f"p^e if {EVIL.format('e')}; 1", FORMULA),
    367514: (f"p^e if {ODIOUS.format('e')}; 1", FORMULA),
    367698: (f"p^(e-last(k,e,{ODIOUS.format('k')}))", FORMULA),
    367699: (f"p^(e-last(k,e,{EVIL.format('k')}))", FORMULA),
    367931: (f"p^(first(k,e,{ODIOUS.format('k')})-e)", FORMULA),
    367932: (f"p^(first(k,e,{EVIL.format('k')})-e)", FORMULA),
    367933: (f"p^first(k,e,{ODIOUS.format('k')})", FORMULA),
    367934: (f"p^first(k,e,{EVIL.format('k')})", FORMULA),
    368170: ("1 if e<=2; p^e if e%2=1; p^(e-1)", FORMULA),
    368171: ("p^e if e<=2; 1 if e%2=1; p", FORMULA),
    368172: ("1 if e<=2; e+1 if e%2=1; e", FORMULA),
    368542: (f"e+1 if {MERSENNE}; 1", FORMULA),
    368543: (f"e+1 if {POWER_OF_2.format('(p-1)')}; 1", FORMULA),
    368544: ("e+1 if A010052(p-1)=1; 1", FORMULA),
    368980: ("0 if e%2=1; A000005(e/2)", FORMULA),
    369307: ("2 if e%2=1; e/2", FORMULA),
    371285: ("product(k,1,primepi(p),(A000040(k) if primepi(p)%k=0; 1))^e", "the formula in the entry, and the definition of A275700"),
    372574: ("(e%2=0) if p<=3; 1", FORMULA),
    372692: ("product(k,0,log(e,2),(p^(2^k)+1 if 2^k<e and bitand(e,2^k)=0; 1))", FORMULA),
    372881: (f"sum(j,0,e,sum(k,0,e,{GCD_WEIGHT.format('j')}*{GCD_WEIGHT.format('k')}*p^(2*e+min(j+k,e)-j-k-2)))", FORMULA),
    372906: (f"sum(j,0,e,sum(k,0,e,{GCD_WEIGHT.format('j')}*{GCD_WEIGHT.format('k')}*p^(2*e-2-min(j+k,e))))", FORMULA),
    373060: (f"sum(i,0,e,sum(j,0,e,sum(k,0,e,{GCD_WEIGHT.format('i')}*{GCD_WEIGHT.format('j')}*{GCD_WEIGHT.format('k')}"
             "*p^(3*e-3-min(i,min(j,k))-j-k))))", FORMULA),
    374016: ("e%4=0", DEFINITION),
    374053: ("0 if p=3; (e%2=1) if p%3=1; (e%2=0)", DEFINITION),
    374366: ("1 if p=2; 1-kronecker(-4,p)", FORMULA),
    374539: (over_bits("p^(2^(k+1))+1"), FORMULA),
    376294: ("p*10^(log(e,10)+1)+e", FORMULA),
    376887: ("product(k,1,5,floor(e/A000142(k))%(k+1)+1)", FORMULA),
    376888: ("product(k,1,5,(p^(A000142(k)*(floor(e/A000142(k))%(k+1)+1))-1)/(p^A000142(k)-1))", FORMULA),
    378221: ("-nextprime(p)-1 if e=1; nextprime(p) if e=2; 0", FORMULA),
    379028: ("A000005(e+1)", FORMULA),
    379109: (f"(-2 if e=1; 0) if p=2; (-p if e=1; -1 if e=2; p if e=3; 0) if {MERSENNE}; -(p+1) if e=1; p if e=2; 0", FORMULA),
    379219: (f"-1 if p=2; (1-p if e=1; -p if e=2; 0) if {MERSENNE}; -p if e=1; 0", FORMULA),
    379457: ("root(p,e)", DEFINITION),
    382265: ("A018252(primepi(p))^e", DEFINITION),
    382490: ("2^A000120(e) if p<=3; 1", FORMULA),
    383657: ("numerator(coeff((1-x)^(-3/2)))", DEFINITION),
    383658: ("denominator(coeff((1-x)^(-3/2)))", DEFINITION),
    383705: ("numerator(coeff((1-x)^(-2/3)))", DEFINITION),
    383793: ("numerator(coeff((1-p*x)^(-1/3)))", DEFINITION),
    383794: ("denominator(coeff((1-p*x)^(-1/3)))", DEFINITION),
    383865: (f"1+sum(k,1,e,{INFINITARY})", FORMULA),
    383866: (f"1+sum(k,1,e,(p^k if {INFINITARY}; 0))", FORMULA),
    383867: (f"1+sum(k,1,e,(p^k if e%k=0 and {SQUAREFREE.format('k')}; 0))", FORMULA),
    384249: ("p if e=1; p^e-p^(e-2^valuation(2*floor(e/2),2))", "a formula in the entry, and that of A065176"),
    384557: (f"sum(k,1,e,({UNITARY} and k%2=1))", DEFINITION),
    384912: (f"coeff(1/product(k,1,e,(1-x^k if {SQUAREFREE.format('k')}; 1)))", DEFINITION),
    384913: (f"coeff(1/product(k,1,e,(1-x^k if k in {FIBONACCI}; 1)))", DEFINITION),
    384914: ("coeff(1/product(k,1,root(e,2),1-x^(k^2)))", DEFINITION),
    384915: ("coeff(1/product(k,1,min(e,p),1-x^k))", DEFINITION),
    384916: ("coeff(1/product(k,1,min(e,p-1),1-x^k))", DEFINITION),
    385043: (f"1+p^e if {POWER_OF_2.format('e')}; 1", DEFINITION),
    385418: ("coeff(1/product(k,1,log(e+1,2),1-x^(2^k-1)))", DEFINITION),
    386469: ("p^(root(e,2)^2)", FORMULA),
    386470: ("root(e,2)+1", TYPO + "it counts the squares up to e"),
    386471: ("sum(k,0,root(e,2),p^(k^2))", FORMULA),
    387298: ("((e^2)%3)*(-1)^floor((e-1)/3)", FORMULA),
    387377: ("3^e if p=2; 5^e if p=3; 2^e if p=5; p^e", DEFINITION),
    387942: ("sum(k,0,log(2*p,3),floor((2*p+3^k)/(2*3^k))%3!=0)^e", "its name: the digit at 3^k is that of p rounded to 3^k"),
    389073: (f"({SHIFTED}^(e+1)-1)/({SHIFTED}-1)", DEFINITION),
    389081: (f"p^e*({SHIFTED}^(e+1)-1)/({SHIFTED}-1)", DEFINITION),
    389082: (f"A000203(p^e)*{SHIFTED}^e", DEFINITION),
    389092: ("(3 if p=2; nextprime(p,p%4,4))^e", DEFINITION),
    390370: (f"1 if e%2=0; 1+p*{over_bits('1+p^(2^k)', 1)}", FORMULA),
    390556: ("sum(k,1,2*e,(p^k if (2*e)%k=0; 0))", FORMULA),
    390863: ("1+(p-1)*sum(k,1,e,(p^(k-1) if bitand(k,e)=k; 0))", FORMULA),
    392448: ("sum(k,0,valuation(e,2),p^(2^k))", FORMULA),
    392449: (f"sum(k,1,e,({UNITARY} and k%2=0))", FORMULA),
    392450: (f"sum(k,1,e,({UNITARY} and {SQUAREFREE.format('k')}))", FORMULA),
    392630: (f"sum(k,1,e,(e%k=0 and {POWER_OF_2.format('(k+1)')}))", DEFINITION),
    393214: ("binomial(e+3,3)^2", DEFINITION),
    394255: ("1+sum(k,0,log(e,2),(p^(2^k) if bitand(e,2^k)!=0; 0))", FORMULA),
    395769: ("p^(e-1)*(p-kronecker(-8,p))", DEFINITION),
    398964: ("coeff((1+4*x^2-1024*x^6)/((1-4*x)*(1-2048*x^6))) if p=2; "
             "coeff((1+54*x^2-59049*x^6)/((1-9*x)*(1-177147*x^6))) if p=3; "
             "p^2 if e=1; p^(2*e-2)*(p^2-1)+(p^(2*e-1) if e<=3; p^5*(gcd(3,p-1)*(p-1)*p^(2*e-7)+"
             "(p^(2*e-7) if e<=5; p^6 if e=6; p^6*a(p^(e-6)))))",
             "the entry for p = 2 and 3, and counting by hand for the others, as its formula is wrong for 7^4"),
    399789: ("(2 if e=1; 3*2^(e-1)) if p=2; p^(e-1)*(p-curve(0,0,0,-1,0))", FORMULA),
    400138: ("sum(k,0,e,bitand(k,e-k)<=1)", "its name, and that gcid(p^j, p^k) = p^bitand(j, k)"),
    400145: ("sum(k,0,e,(2^k if bitand(k,e-k)=0; 0)) if p=2; (p^(e+1)-1)/(p-1)", FORMULA),
    400393: ("sum(k,0,e,p^bitand(k,e-k))", FORMULA),
    400870: ("sum(j,0,e,sum(k,0,e-j,(bitand(j,e)=j and bitand(k,e)=k and bitand(j+k,e)=j+k)))", DEFINITION),
    400871: ("sum(j,1,2*e,sum(k,1,2*e-j,((2*e)%j=0 and (2*e)%k=0 and (2*e)%(j+k)=0)))", DEFINITION),
    400874: (over_bits("p^(2^k)+2"), FORMULA),
    401302: ("((p^p-1)/(p-1))^e", DEFINITION),
    401696: ("A000110(A000120(e))", FORMULA),
    401699: ("coeff(product(k,1,e,(1+x^k if bitand(k,e)=k; 1)))", DEFINITION),
    402247: ("sum(k,0,e,(p^k if bitand(k,e-k)<=1; 0))", "its name, and that gcid(p^j, p^k) = p^bitand(j, k)"),
    402248: ("sum(k,0,e,(p^k if bitand(k,e-k)=0 or bitand(k,e-k)%2=1; 0))", "its name, and that gcid(p^j, p^k) = p^bitand(j, k)"),
    402249: ("sum(k,0,e,(p^k if bitand(k,e-k)!=1; 0))", "its name, and that gcid(p^j, p^k) = p^bitand(j, k)"),
} | {id: (modules(discriminant), DEDEKIND) for id, discriminant in MODULE_DISCRIMINANTS.items()}

# Those that were derived for this project, because the entry states no formula, or a wrong one. The page says so.
# tests/test_multiplicative_by_hand.py compares all of them with a direct count.
DERIVED = MODULE_DISCRIMINANTS.keys() | {
    52273, 52274, 52275, 60457, 85310, 85311, 85312, 85313, 85314, 87412, 87785, 98513, 155919, 182158, 184997,
    226756, 227553, 227628, 227867, 228849, 236553, 261928, 276270, 289460, 290309, 293482, 293483, 293484,
    327790, 398964,
}
