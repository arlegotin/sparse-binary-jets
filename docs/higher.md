# Pure coefficients above order three

Theorem H1 (finite certificate) stands alone. H2–H3 audit the proposed
induction. H4–H6 give a separate, faster growth bound derived in this
cycle. Both proofs use ordinary integer Laurent series. They do not
determine uniform overhead in these dimensions.

**Conclusion.** For every r≥4 the minimum weight for $(0^r,m)$ is zero
for zero, $2^r$ for odd m and $2^{r+1}$ for even nonzero m. Moreover
for odd m one can use
$$D \le |m| + \exp(O(3^{r/2})).$$
The implicit factor here is enormous. This improves the *construction*
in the brief, without a claim about optimal dependence on r.

## H1. Order four

Each row has jet (0,0,0,1).

    A   0 1 137 142 234 251 257 270
    B   0 11 101 154 168 227 283 300
    C   1 44 138 265 285 374 938 943

Of the positive odd pair differences only 17,115 occur in both A and
B. Neither occurs in C. For positive odd m choose a row lacking the
gap m and multiply by $1+X^m$. No terms coincide. The next coefficient
is exactly m because the second factor vanishes at −1. A shift by one
handles a negative sign. Degree ≤943+|m|+1. D1 gives optimality and
settles zero and the even case for all orders.

## H2. Normalization and seeds

Write $f_P(z)=z^{-r}P(-1+z)$. A centered unit of order r has
$f=1+bz^2+cz^3+\cdots$ and weight $2^r$. D1 modulo $2^{r+3}$
gives even b. The reflection $P^*=X^rP(X^{-1})$ has series
$f(z/(z-1))$, by cancellation of the order-r factors. Its b agrees,
and its cubic is $2b-c$. If $|f_j|\le(2R)^j$ then for j≥1 the reflected
coefficient is bounded by
$\sum_{i=1}^j(2R)^i\binom{j-1}{i-1}=2R(1+2R)^{j-1}\le(3R)^j$.
For centered P,Y the normalized series of $P+XY$ one order higher is
$$g=f_Y+(f_P-f_Y)/z.$$
Here $g_0=1$, $g_1=t=b_P-b_Y$. The even shift by t centers this unit
if the sum was binary. Its second coefficient is $g_2-(t^2+t)/2$,
its third is $g_3-tg_2+(t^3-t)/3$. For nonzero integral t,
$|\binom tj|\le|t|^j$ since in the negative case multisets are
bounded in number by ordered tuples. This justifies convolution for
either sign, including infinite Laurent expansions.

Use $P=X^xB,Q=X^yA$ at r=3, with x=11895086 and y=1472696.
Their unshifted next entries are exactly x and y. After shifting,

|seed|b|c|
|---|---:|---:|
|P|−70748367326916|561045801898824437574|
|Q|−1084652396556|1065023442847150674|

For j≥2 before shifting, $8\cdot300^{3+j}/(3+j)!\le x^j$
by j=2 and successive ratios. The constant and linear bounds hold by
inspection. Convolution costs at most $(j+1)x^j\le(2x)^j$.

## H3. Original one-order induction

Take R≥$10^6$, r≤R/100, P within R/10 of σR (σ=±1), Q within R/4 of
zero, $|b_P|\ge0.4R^2, |b_Q|\le0.1R^2$, and the series bound of H2.
The seeds qualify with R=x. For odd m, both $P+X^mQ$ and
$P+X^mP^*$ have new leading coefficient m from $X^m=-(1-z)^m$.
A collision requires m within 0.35R of σR or within 0.2R of
$2\sigma R-r$, respectively. These intervals are disjoint. Both
sums work at m=1. Use the first centered by $t=b_P-b_Q$ for the next
P, and the second already centered for Q. Raw positions are within
1.2R of zero, so $R'=|t|\ge0.3R^2$ and $\sigma'=\operatorname{sgn}t$
give the support and index requirements. For j≥2
$|g_j|\le3(3R)^{j+1}\le0.001(R')^j$ since the ratio at two is
≤900/R and decreases thereafter. H2 gives the required b bounds
($0.5-0.001-1/(2R')>0.4$) and convolution gives
$(j+1)(R')^j\le(2R')^j$ for all j. This proves the original
induction. The growth of log R here is of order $2^r$.

## H4. Two orders per step

Maintain **two positive centers** x>y with supports P,Q of odd order
r≥3 within w of x,y respectively. Write $h=\min(y,x-y)$. Require
$$x\ge10^7,\quad h\ge3x^{4/5},\quad 20(w+r+3)\le h,$$
$$|f_j|\le(2x)^j,\qquad
 |3c_P-x^3|,\ |3c_Q-y^3|\le0.03h^3.$$
H2 supplies these directly with w=300 (the larger cubic discrepancy
divided by $h^3$ is below 0.021).

Define $S(P)=P+XP^*$ at order r+1. This is centered with
$b_{S(P)}=2c_P-b_P$. Form two raw words of order r+2,
$$G_+=S(P)+X S(Q^*),\qquad G_-=S(P)+X S(Q).$$
The four pieces of each lie around $x,-x,y,-y$ within w+r+2,
so both are binary. Their new linear entries are
$$t_+=2c_P-b_P-3b_Q+2c_Q,\qquad
t_-=2c_P-b_P-2c_Q+b_Q.$$
Both are even. Center by their respective shifts, and set
$x'=t_+,y'=t_-$. Each t differs from
$\frac23(x^3\pm y^3)$ by at most
$0.04h^3+16x^2<0.05h^3$. Thus
$$0.6x^3\le x'\le2x^3,\qquad h'=\min(y',x'-y')\ge0.6h^3.$$
Indeed $x^3-y^3\ge(x-y)^3$ and the difference of the approximations
is $4y^3/3$. Consequently $h'\ge16.2 x^{12/5}\ge3(x')^{4/5}$.
Use $w'=2x$ since the raw positions have absolute value ≤x+w+r+2.
Then $20(w'+r+5)\le h'$.

## H5. All coefficients in the faster induction

For j≥2 the series of any S used above has j-th entry bounded by
$1.4(3x)^{j+1}$ by H2, including $S(Q^*)$ because one summand has
the unreflected bound and the other the reflected bound. Explicitly
$1+(2/3)^{j+1}+1/(3x)<1.4$. Applying the same series identity again,
the series g of either G satisfies
$|g_j|\le3(3x)^{j+2}$ for j≥2. This is ≤$(x')^j$ at two and then
by ratios. Its first two entries are 1 and t≤x'. H2 convolution
therefore gives the entire required bound. For either new cubic,
$$|3c'-t^3|\le t+3t|g_2|+3|g_3|
\le 2x^3+1458x^7+2187x^5<1460x^7\le0.03(h')^3.$$
The last inequality uses $0.03(16.2)^3 x^{1/5}>1460$ for
$x\ge10^7$. This closes the induction for unbounded order.

## H6. Readout and size

At order r+1 use $P+X^mQ$ or $P+X^mP^*$. Their collision centers
are x−y and 2x−r with radii 2w, hence disjoint. At r+2 use
$S(P)+X^m S(Q)$ or $S(P)+X^m S(P)$. The first collision set lies
near $\pm x\pm y$, the second near 0 or ±2x, each within
$2(w+r+1)$. Their centers differ by at least h. Thus one sum always
works, and centering of the inputs gives the coefficient m for
either sign. Translate **only the final output** by the smallest
nonnegative even shift clearing any negative positions. The degree
is at most $|m|+4x+2$ since the unshifted constituents lie inside
[−2x,2x]. Now $\log x'\le3\log x+\log2$ proves the claimed bound.

The two recursions use sparse arrays of positions only. The original
radii at orders 3 through 9 have 8,14,28,55,109,217,434 digits.
The new larger centers at 3,5,7,9 have 8,22,64,190. The tests force
each attempted branch to collide using actual odd cross differences,
check both output signs, all positions and the series up to j=8.
These finite tests are separate from the all-coefficient proof.

### Additional sparse check

The two-order step also gave 2,048 positions per seed at r=11 and
a larger center of 570 digits. This optional calculation is outside
the timed manifest. Check it without converting the long series
coefficients to decimal.

~~~sh
python3 - <<'PY'
from jets.lift import coefficients, double_step, seeds
p,q = seeds()
for r in range(3,10,2):
    (p,x),(q,y) = double_step(p,q,r)
    a,b = coefficients(p,r+2), coefficients(q,r+2)
    g = min(y,x-y)
    assert g**5 >= 3**5*x**4
    assert all(abs(c) <= (2*x)**i for row in (a,b) for i,c in enumerate(row))
    assert all(100*abs(3*row[3]-h**3) <= 3*g**3 for row,h in ((a,x),(b,y)))
    print(r+2, len(p.positions), len(str(x)))
PY
~~~
