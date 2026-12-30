"""Formulas and transforms for sequences of the family TF whose entries don't have one that transforms.py can read.

They are in the language of src/native/transforms.cpp. fit_formula compares each with all known terms, like those from the
names. Where nothing else is said, the formula is what the name or a formula in the entry says, written out.
"""

# The ménage hit polynomials: ways to seat n couples so that exactly j stay together, on a circle and in a row.
# See Riordan, "An Introduction to Combinatorial Analysis", chapter 8, and A058087 and A058057.
ON_A_CIRCLE = "sum(k={j},n,(-1)^(k-{j})*binomial(k,{j})*2*n*binomial(2*n-k,k)*(n-k)!/(2*n-k))"
IN_A_ROW = "sum(k={j},n,(-1)^(k-{j})*(n-k)!*binomial(k,{j})*binomial(2*n-k,k))"

# A000179, but with the values 1, -1 for n = 0, 1, for which its sum holds
MENAGE = "if({m}<2,1-2*({m}),sum(k=0,{m},(-1)^k*2*({m})*binomial(2*({m})-k,k)*({m}-k)!/(2*({m})-k)))"

# Differences of reciprocals of unity: (n+1)!^p times the n-th difference of 1/x^p
RECIPROCALS = "(n+1)!^{p}*sum(k=1,n+1,(-1)^(k+1)*binomial(n+1,k)/k^{p})"

# Column k of the Eulerian numbers, A008292
EULERIAN = "sum(j=0,{k},(-1)^j*binomial(n+1,j)*({k}-j)^n)"

# The coefficient of x^n in the Legendre polynomial P_(n+2k), without its sign. It is times the power of 2 that makes all
# coefficients of this polynomial whole numbers: 2^m has m - (the ones in the binary digits of m) of them too many.
LEGENDRE = "binomial(n+2*{k},{k})*binomial(2*n+2*{k},n+2*{k})/2^digitsum(n+2*{k},2)"

# The number of (i, j) with i^2 + j^2 <= m, for m = A000099(n)
IN_CIRCLE = "1+4*sum(k=1,floor(sqrt(A000099(n))),floor(sqrt(A000099(n)-k^2))+1)"

PHI, INVERSE_PHI, INVERSE_PHI_2 = "(1+sqrt(5))/2", "(sqrt(5)-1)/2", "(3-sqrt(5))/2"  # 1/phi and 1/phi^2

LOGARITHMIC = "sum(k=0,n+1,(-1)^(n+1-k)*stirling1(n+1,k)/(k+1))/(n+1)!"  # the integral of x(x-1)...(x-n)/(n+1)!
ADAMS = "sum(k=0,n,(-1)^k*stirling1(n+1,k+1)/(k+1))/n!"  # the integral over [0,1] of (1-x)(2-x)...(n-x)/n!
COSECANT = "-2*(2^(2*n-1)-1)*A027641(2*n)/A027642(2*n)"

BY_HAND = {
    33: ON_A_CIRCLE.format(j=2),
    36: f"round({IN_CIRCLE}-pi*A000099(n))",
    38: "2*A000007(n)",
    # Sum of phi(2d) 2^(2n/d) / 4n over the d | 2n, from the Maple program
    116: "sumdiv(k,2*n,A000010(2*k)*2^(2*n/k))/(4*n)",
    # half of the sequences are the same backward: A000011(2n) = (A000013(2n) + 2^n) / 2
    117: "(A000116(n)+2^n)/2",
    159: ON_A_CIRCLE.format(j=3),
    181: ON_A_CIRCLE.format(j=4),
    185: ON_A_CIRCLE.format(j=5),
    222: IN_A_ROW.format(j=2),
    270: "+".join(MENAGE.format(m=m) for m in ("n+1", "n", "n-1")),
    323: IN_CIRCLE,
    # Dumont and Randrianarivony: a(n) = (-2)^(2-n) * the sum of binomial(n,k) (1 - 2^(n+k+1)) B(n+k+1)
    366: "(-2)^(2-n)*sum(k=0,n,binomial(n,k)*(1-2^(n+k+1))*A027641(n+k+1)/A027642(n+k+1))",
    367: "A027641(2*n)",
    # Touchard: the convolution of sigma with itself is (5 sigma_3(n) - (6n - 1) sigma(n)) / 12
    385: "(5*A001158(n+1)-(6*n+5)*A000203(n+1))/12",
    386: IN_A_ROW.format(j=3),
    424: RECIPROCALS.format(p=2),
    450: IN_A_ROW.format(j=4),
    505: EULERIAN.format(k=5),
    514: EULERIAN.format(k=6),
    618: "A000616(n)-A000616(n-1)",
    660: "boustrophedon(terms(0,max(n,n=0)))",
    661: "shifted_by_boustrophedon(1,0)",
    667: "boustrophedon(terms(0,1))",
    674: "boustrophedon(terms(0,2-(n=0)))",
    687: "boustrophedon(terms(0,if(n=0,1,F(n-1))))",
    697: "boustrophedon(terms(0,if(n=0,1,n^2)))",
    708: "A000111(n+1)-2*A000111(n)",
    718: "boustrophedon(terms(0,if(n=0,1,n*(n+1)/2)))",
    732: "boustrophedon(prepend(A000040,1))",
    734: "boustrophedon(terms(0,if(n=0,1,2^(n-1))))",
    736: "boustrophedon(prepend(A000108,1))",
    737: "boustrophedon(terms(0,n+1))",
    738: "boustrophedon(A000045)",
    744: "boustrophedon(skip(A000045,1))",
    745: "boustrophedon(terms(0,(n+1)^2))",
    746: "boustrophedon(terms(0,(n+1)*(n+2)/2))",
    752: "boustrophedon(terms(0,2^n))",
    753: "boustrophedon(A000108)",
    754: "boustrophedon(terms(0,2*n+1))",
    756: "boustrophedon(terms(0,n<2))",
    764: "boustrophedon(A000110)",
    779: "2*A001147(n)-(n-1)!*2^(n-1)",
    994: "shifted_by_binomial(1,0)",
    995: "shifted_by_binomial(0,1)",
    996: "shifted_by_binomial(1,0,0)",
    1036: "sums(prepend(skip(A001037,2),1))",  # the comment "omitting A001037(1)" explains why
    1067: "numerator(A027641(2*n)/(A027642(2*n)*2*n))",
    1236: RECIPROCALS.format(p=3),
    1237: RECIPROCALS.format(p=4),
    1238: RECIPROCALS.format(p=5),
    1243: EULERIAN.format(k=7),
    1244: EULERIAN.format(k=8),
    1461: "sums(terms(1,sumdiv(k,n,A008683(n/k)*L(k))/n))",
    1463: "sums(A001462)",
    # the derivatives of 1/(1-x) at 1/2 and similar, as polynomials in n
    1564: "n!*(n^2+n+1)",
    1565: "n!*(n^3+3*n^2+5*n+2)",
    1688: "n!*(n^4+6*n^3+17*n^2+20*n+9)",
    1689: "n!*(n^5+10*n^4+45*n^3+100*n^2+109*n+44)",
    1800: LEGENDRE.format(k=1),
    1801: LEGENDRE.format(k=2),
    1802: LEGENDRE.format(k=3),
    # Vaclav Kotesovec's recurrence
    1825: "(12*n^2+12*n+11)*a(n-1)-(4*n^2+3)*(12*n^2+1)*a(n-2)+(2*n-1)^6*a(n-3)",
    # n a(n) = 3 (2n-1) a(n-1) - (n-1) a(n-2)
    1850: "(3*(2*n-1)*a(n-1)-(n-1)*a(n-2))/n",
    1896: f"numerator({COSECANT})",
    1897: f"denominator({COSECANT})",
    2039: "inverse_convolution(A143348)",
    2122: "convolution(A002121,A002121)",
    2125: "convolution(*,*)".replace("*", "inverse_convolution(terms(0,if(n=0,1,-and(n>2,isprime(n)))))"),
    2206: f"numerator({LOGARITHMIC})",
    2207: f"denominator({LOGARITHMIC})",
    2208: f"numerator({ADAMS})",
    2209: f"denominator({ADAMS})",
    # n is floor(k phi) or floor(k phi^2) for one k, and then it is swapped with the other one, k further or back
    2251: f"if(floor(floor((n+1)*{INVERSE_PHI})*{PHI})=n,n+floor((n+1)*{INVERSE_PHI}),n-floor((n+1)*{INVERSE_PHI_2}))",
}
