#import "diagrams.typ": levy-area, unit-grid, refine-grid, intro-grid, levy-curve-area

#let integersq= $ZZ^2$

#align(center, "GRID AND GRID REFINEMENT")

We begin with the simple idea of moving on a square grid labeled by pair of integers $(m,n) in ZZ^2$..
Each movement (right 'r', left 'l', up 'u', or down 'd') account for 1 unit. By recording paths as compositions of these steps, we obtain a structure for the free Monoid on 4 generators $ M = {w = a_1, dots, a_k | k in ZZ_(gt.eq 0), a_i in {r,d,u,l}}$ where w = words.

#intro-grid

#rect(
  list(
    [a word $w in M$ = a path],
  [composition of words = concatenation of paths],
  [The grid $ZZ^2$ is an abelian group where order doesn't matter and a point $m,n$ on the grid can be represented as  $x^m, y^n$]
  )
)

There exists a homomorphism $psi$ from M to $ZZ^2$ given by $ psi: M -> ZZ^2 ;psi(u) = y, psi(d) = y^(-1), psi(r) = x, psi(l) = x^(-1) $

For example, for the path $w = r d r u r u l$ $ psi(w) = psi(r)psi(d)psi(r)psi(u)psi(r)psi(u)psi(l) => x y^(-1) x y x y x^(-1) = x^2y $

Realistically, two paths like $r l$ and doing nothing at all should be considered the same, because both leave you at the starting point.
In the free monoid $M$, they are not the same, since there are no inverses to cancel a step with its opposite.

We can set a rule by choosing to ignore backtracking (introduce inverses) i.e $l = r^(-1), d=u^(-1)$. This gives us a free group $F$ on 2 generators r and u such that $r r^(-1) = 1; u u^(-1) = 1$.\
#align(center, $F={w=b_1,dots,b_k | k in ZZ_(gt.eq 0), b_i in {r,r^(-1),u,u^(-1)}}$)

#rect[
  Then we have the sequence of homomorphisms
  $ overparen(M->^psi F ->^phi integersq, gamma) $
]

So far, we have described paths purely as sequences of steps. We now allow formal combination of paths where each path can have a coefficient and we can add and multiply them in a way that shows how movements combine.

$ RR(ZZ) = { dots a_1x^(-1) + a_0 + dots + a_1x + a_2x^2 + dots} = R[x,x^(-1)]$ a.k.a Laurent polynomials.\

$ R[A(x,y)] = R(integersq) = { dots + a_(-1,0) x^(-1) + a_(0,0) + a_(1,0) x + a_(0,-1) y^(-1) + a_(0,1) y + a_(1,1)x y + dots } \
= sum_(m,n in ZZ) a_(m,n) x^m y^n = R[x^(plus.minus), y^(plus.minus)]$

#rect(
[$RR(F(r,u)) = sum_(w in F) a_w w = RR<r^(plus.minus), u^(plus.minus)>$

$RR<u,d,r,l> -> RR<r,u> -> RR[x^(plus.minus), y^(plus.minus)] -> RR$
\
$RR<r, d, u, l> subset.eq RR_(gt.eq 0)<r, d, u, l>$\
$RR<r, u> subset.eq RR_(gt.eq 0)<r, u>$\
$RR[x^(plus.minus), y^(plus.minus)] subset.eq RR_(gt.eq 0)[x^(plus.minus), y^(plus.minus)]$.]
)

If the coefficients $sum_(m,n in ZZ) a_(m,n) = 1 in RR$, this gives us a probability of taking a random walk on the grid. $P(integersq)$ is closed under multiplication and multiplying two such expressions just means taking one random step after another.

#rect(
[
$P(F_2) -> P(integersq)$- probability distribution on lattice paths

$sum_(w_1,w_2) P(w_1, w_2)w_1 w_2 = sum_(w_1, w_2)P(w_1)P(w_2)w_1w_2$
])
// **

== #underline("Refining Grids")

We want to be able to describe any possible path on the grid. To achieve this, one can approximate a path on a grid and increase the resolution.

#unit-grid

#refine-grid

$RR<x^(1/n), y^(1/n)> subset.eq RR<x^(plus.minus), y^(plus.minus)>$ - non-commutative.\
$RR[x^(1/n), y^(1/n)] subset.eq RR[x^(plus.minus), y^(plus.minus)]$ - commutative.

Instead of thinking of a translation as one big move, we imagine it as the result of many tiny moves added together. We can use exponential expressions to describe how these small changes build up into a full movement.

Writing $x$ and $y$ in a general case as $x=e^u$, $y=e^v$, $x=(e^u)^(1/n)$. Now, we can expand using power series

#rect[
  Recall: Taylor's expansion of f(x) at a:
  $ f(x) = sum_(n=0)^infinity  frac(f^(n)(a), n!)(x-a)^n $
  $ e^u = sum_(n=0)^infinity  frac(1,n!)u^n $

$(m,n) |-> x^m, y^n |-> exp(m n+n v)$
]
The corresponding power series ring is $ RR[ |u,v| ] = {f(u,v) = sum_(i,j=0)a_(i j)u^i v^j} $ with $u$ and $v$ acting as directional derivatives:
$ u*f = frac(d,d t)(e^(u)*f)(a,b) = frac(d, d t)(f(a, b)) = frac(partial f, partial t)(a,b) $
$ v*f = frac(d,d s)(e^(v)*f)(a,b) = frac(d, d s)(f(a, b)) = frac(partial f, partial s)(a,b) $
The non-commutative power series ring is $RR<<u,v>>$.

#rect[
Translation by 1 unit: $x = tau_1 = e^u$\

Translation by t units is $x^t= tau_t = (e^u)^t$

$tau_t = e^(t u)$ ; $frac(d,d x)e^(t u) = u e^(t u) => u$ is the infitessimal generator of translation to the right.

On the plane $RR^2$,\
$x: RR^2 -> RR^2 ; (t,s) |-> (t+1, s)$\

$y: RR^2 -> RR^2 ; (t,s) |-> (t, s+1)$

  You can get the translation by taking the derivative.\
  $e^(k partial_t) = sum_(n=0)^infinity  frac(k^n, n!)(partial_t)^n$\

  $e^(k partial_t)(f(t)) = sum_(n=0)^infinity  frac(k^n, n!)(partial_t)^n (f(t))$\

  $= sum_(n=0)^infinity  frac(f^n (t), n!)k^n = f(t+k)$

$integersq -> RR^2 -> R[ |u,v| ]; (a,b) |-> exp(a u + b v)$

$(e^(t u)*f)(a,b) = f(a+t, b)$\

$u*f = frac(d,d t)|_(t=0)(e^(t u)*f)(a,b) = frac(d, d t)|_(t=0)(f(a+t, b)) = frac(partial f, partial t)(a,b)$

$frac(d, d r)|_t=0 exp(r(t u + s v))*f = frac(partial f, partial t)t + frac(partial f, partial s)s\
(t u + s v)*f(a,b) = t u + s v = t partial_t + s partial_s$
]

=== #underline("Notes")

#list(
  [$u "and" v$ are tangent vectors/directional derivatives.],
  [We are not using the ring of polynomial derivatives because we cant get back to the monoid on 4 generators so we use the ring of power series.],
  [We are working in the non-commutative power series ring so $e^u e^v != e^(u+v).$]
)


In general, the order in which we perform motions can matter.
Taking a step in one direction and then another does not always produce exactly the same effect as doing them in the opposite order.

This shows that the algebra of motions is not always commutative, and this non-commutativity shows how different directions of movement interact.

#rect[
  === Campbell-Hausdorff Formula
$e^u e^v = e^z; z = u+v+q$\
$z = u+v+frac(1,2)[u,v]+frac(1,12)[u,[u,v]]+ dots$

$[u,v] = u v - v u$

#list(
  [$u=partial_t, v=partial_s$ and due to non-commutativity, it doesnt satisfy equality of mixed partials. $frac(partial^2f,(partial_t partial_s)) != frac(partial^2f,(partial_s partial_t))$. Why? - because of the curvature.]
)
Curvature encodes the fact that the order in which you do things make a difference => $x y != y x$

#list(
  [Spaces of paths are universal curved spaces.],
  [Using non-commutative so we can remember the order]
)
]

We can approximate the path up to any order, in this case, we approximate up to the quadratic order.

#rect[
  $ F_2 --> RR<<u,v>> --> R<u,v>slash I^3 = RR plus.o RR u plus.o RR v plus.o RR u^2 plus.o RR u v plus.o RR v u plus.o RR v^2 $
]

== #underline("Example")
Given the path $x^2y^3= e^(2u)e^(3v)$

$ =(1+2u+2u^2)(1+3v+frac(9,2)v^2) $
$ =(1+2u+3v+2u^2+6u v+frac(9,2)v^2) $
$ =1+2u+3v+frac(1,2)(2u+3v)^2+frac(3,2)[u,v] $ (The is exactly the signature of a path)
#rect[
  To get the non-commutative part, take the full quadratic term from the expansion minus the commutative quadratic term

Quadratic term from $e^(2u)e^(3v): Q_(f u l l) = 2u^2+6u v+frac(9,2)v^2 $

The commutative quadratic term will be the $frac("linear term squared", 2)$


$ Q_ (c o m m) = frac((2u+3v)^2,2) =  2u^2+3u v + 3v u+frac(9,2)v^2$

=== Note: If u and v commute, the symmetric product is $u v_(c o m m) = frac((u v + v u ), 2)$

Non-commutative part 
$ Q_ (f u l l) - Q_ (c o m m) = 2u^2+6u v+frac(9,2)v^2 - (2u^2+3u v + 3v u+frac(9,2)v^2) $
$ = 3 u v - 3 v u = 3[u,v] $
]

=== #underline("Interpretation")
#list(
  [The constant term is always 1, which is the starting point],
  [The linear part accounts for the total displacement],
  [The coefficient of the non-commutative part of the quadratic part is the #underline("Levy Area"). From the example, $"Levy Area" = frac(3,2)$]
)

// === #underline("Explanation of Levy Area")

// == #underline("Signature of a path")

#levy-area

The non-commutativity allows for order to matter, taking a step right then up $(u v)$ is different from taking a step up then right $(v u)$. The signature of a path encodes different information at different levels.
#list(
  [The first level is the constant 1, which says a path exists.],
  [The second level which is the linear part describes the displacement of the path. Let $a u + b v$ be the linear part, a is the number of steps to the right and b is the number of steps upward. Here, commutativity holds because u = u],
  [The third level which the quadratic part and where non-commutativity starts. The full quadratic term from the expansion contains both $u v$ and $v u$ as separate objects, because in the non-commutative ring, order is remembered. To bring out what is new at this level, we subtract the commutative part $Q_"comm" = (a u + b v)^2 / 2$, which is already determined by the endpoint alone. What remains after this subtraction is the non-commutative part:
  $ Q_"full" - Q_"comm" = c[u, v] = c(u v - v u) $]
)

The coefficient $c$ of $[u, v]$ is the Lévy Area. To see exactly why, we can see that

$u v$ means horizontal then vertical — moving up at position $t$ sweeps $t$ units of area to its left, above the diagonal.

$v u$ means vertical then horizontal — moving right at height $s$ sweeps $s$ units of area below it, below the diagonal.
#levy-curve-area


Since $S$ is a homomorphism, to show it is injective it suffices to show $ker(S) = {1}$.

Take any non-trivial path $w != 1$ in $F$, written as a reduced word $w = s_1 s_2 dots s_k$ of length $k >= 1$, where each $s_i in {u, u^(-1), v, v^(-1)}$. Since $S$ is a homomorphism:

$ S(w) = S(s_1)S(s_2) dots S(s_k) = e^(s_1)e^(s_2) dots e^(s_k) $

Each factor expands as:

$ e^(s_i) = 1 + s_i + frac(s_i^2, 2!) + dots $

To get the exact word $s_1 s_2 dots s_k$ at level $k$, we must pick the linear term $s_i$ from *every* factor. There is exactly one way to do this, giving coefficient $1 dot 1 dots 1 = 1$. So the term $s_1 s_2 dots s_k$ appears in $S(w)$ with coefficient $1 != 0$.

Since $S(1) = 1$ has no level $k$ terms at all, we conclude $S(w) != 1$, so $w in.not ker(S)$.

Therefore $ker(S) = {1}$, and since $S$ is a homomorphism, $S$ is injective. $square$

=== Examples

*Length 2: $w = r u$*

$ S(r u) = e^u e^v = (1 + u + frac(u^2,2) + dots)(1 + v + frac(v^2,2) + dots) $

Picking the linear term from each factor: $u dot v = u v$ with coefficient $1 dot 1 = 1 != 0$. $checkmark$

*Length 5: $w = r u u r u$*

$ S(r u u r u) = e^u e^v e^v e^u e^v $
$ = (1 + u + dots)(1 + v + dots)(1 + v + dots)(1 + u + dots)(1 + v + dots) $

Picking the linear term from each factor: $u dot v dot v dot u dot v = u v v u v$ with coefficient $1 dot 1 dot 1 dot 1 dot 1 = 1 != 0$. $checkmark$

*General scalar steps: $e^(a u) e^(b v) e^(c u)$*

$ e^(a u) e^(b v) e^(c u) = (1 + a u + dots)(1 + b v + dots)(1 + c u + dots) $

Picking the linear term from each factor: $a u dot b v dot c u = a b c dot u v u$ with coefficient $a b c$. As long as $a, b, c != 0$, this coefficient is non-zero, so $S(w) != 1$. 

.
.
.

=== Differential Equations

A linear system has the form
$ frac(d vec(y), d t) = A(t) vec(y)(t) $
with $vec(y)(t) in RR^n$ and $A(t) in "Mat"(n times n)$.

If $A$ is constant, $vec(y)(t) = exp(t A) vec(c)$ solves the equation for initial data $vec(c)$.

If $A$ depends on time, one might try $vec(y)(t) = exp(B(t)) vec(c)$ where $B(t) = integral_0^t A(s) dif s$, so $B'(t) = A(t)$. Then
$ exp(B(t)) vec(c) = sum_(n=0)^infinity  frac(1, n!) B(t)^n vec(c) . $

For a matrix power, order in the product matters unless matrices commute. By the product rule,
$ frac(d, d t) B(t)^n
  = frac(d B, d t) B^(n-1) + B frac(d B, d t) B^(n-2) + dots + B^(n-1) frac(d B, d t)
  = A B^(n-1) + B A B^(n-2) + dots + B^(n-1) A . $
So
$ frac(d, d t) sum_(n=0)^infinity  frac(1, n!) B(t)^n vec(c)
  = sum_(n=1)^infinity  frac(1, n!) (A B^(n-1) + dots + B^(n-1) A) vec(c) , $
which is not equal to $A(t) vec(y)(t)$ in general. Equality holds if the coefficients commute at all times,
$ A(t_1) A(t_2) = A(t_2) A(t_1) quad forall t_1, t_2 , $
in which case the sum collapses to
$ sum_(n=1)^infinity  frac(n, n!) A B^(n-1) = A sum_(m=0)^infinity  frac(1, m!) B^m = A exp(B(t)) , $
so $vec(y)(t) = exp(B(t)) vec(c)$ is then a solution.

Otherwise $exp(B(t)) vec(c)$ does not solve the ODE because it ignores #underline("time ordering"): for example
$ B(t)^2 = (integral_0^t A(s_1) dif s_1)(integral_0^t A(s_2) dif s_2)
  = integral_0^t integral_0^t A(s_1) A(s_2) dif s_2 dif s_1 $
includes both orders $s_1 < s_2$ and $s_2 < s_1$, whereas evolution along time should respect increasing time. One needs a #underline("time-ordered exponential").

Integrating $vec(y)' = A vec(y)$ from $0$ to $t$ gives
$ vec(y)(t) - vec(y)(0) = integral_0^t A(s) vec(y)(s) dif s ,
  quad vec(y)(t) = integral_0^t A(s) vec(y)(s) dif s + vec(y)_0 . $

Define the map on vector-valued functions
$ T(vec(y))(t) := integral_0^t A(s) vec(y)(s) dif s + vec(y)(0) . $
A solution is a #underline("fixed point") $vec(y) = T(vec(y))$.

#rect(inset: 8pt)[*Re-iterate.* Plug $vec(y)$ back into itself under $T$.]

=== Picard iteration and iterated integrals

Starting from
$ vec(y)(t) = vec(y)_0 + integral_0^t A(s) vec(y)(s) dif s , $
set $vec(y)_(0)(t) = vec(y)_0$ and
$ vec(y)_(n+1)(t) = vec(y)_0 + integral_0^t A(s) vec(y)_n(s) dif s . $

Then
$ vec(y)_1(t) = vec(y)_0 + integral_0^t A(s_1) dif s_1 , vec(y)_0 , $
$ vec(y)_2(t) = vec(y)_0 + integral_0^t A(s_1) dif s_1 , vec(y)_0 + integral_0^t integral_0^(s_1) A(s_1) A(s_2) dif s_2 dif s_1 , vec(y)_0 , $
and continuing,
$ vec(y)(t) = vec(y)_0 + integral_0^t A(s_1) dif s_1 , vec(y)_0 + integral_0^t integral_0^(s_1) A(s_1) A(s_2) dif s_2 dif s_1 , vec(y)_0 + dots $

Write the #underline("time-ordered exponential operator") (formal series in iterated integrals)
$ cal(T)_("exp")(A)(t)
  = "id"
  + integral_(t > s_1 > 0) A(s_1) dif s_1
  + integral_(t > s_1 > s_2 > 0) A(s_1) A(s_2) dif s_2 dif s_1
  + dots
  = "id" + sum_(n=1)^infinity  integral_(t > s_1 > dots > s_n > 0) A(s_1) dots A(s_n) dif s_n dots dif s_1 . $

Define $T_n(A)(t)$ to be the $n$-th iterated-integral term in the sum. Then
$ T_n(A)(t) = integral_0^t dif s_1 , A(s_1) , T_(n-1)(A)(s_1) quad (n >= 1) . $
These are #underline("iterated integrals") in the sense of K.~T.~Chen.

If $T(t) = sum_(n=0)^infinity  T_n(t)$ with $T_0 = "id"$, then $frac(d, d t) T_n(t) = A(t) T_(n-1)(t)$ by differentiating the outer integral, hence
$ frac(d, d t) T(t) = sum_(n=1)^infinity  A(t) T_(n-1)(t) = A(t) sum_(m=0)^infinity  T_m(t) = A(t) T(t) , $
so the series solves $T' = A T$.

For a constant seed vector $vec(c)$, the Picard limit is
$ [ "id" + sum_(n=1)^infinity  integral_(0 < s_n < dots < s_1 < t) A(s_1) dots A(s_n) dif s_n dots dif s_1 ] vec(c) . $

If $R$ is the Picard operator $R(vec(y))(t) = vec(y)_0 + integral_0^t A(s) vec(y)(s) dif s$ and $R$ is continuous, and $hat(vec(y))(t) := lim_(n -> infinity) R^n(vec(c))$ exists, then
$ R(hat(vec(y))) = R(lim_(n -> infinity) R^n(vec(c))) = lim_(n -> infinity) R^(n+1)(vec(c)) = hat(vec(y)) , $
so $hat(vec(y))$ is a fixed point of $R$.

==== Convergence and the simplex

Let $Delta_t^n = { (s_1, dots, s_n) | 0 <= s_n <= dots <= s_1 <= t }$. Its Euclidean volume is $op("vol")(Delta_t^n) = t^n / n!$ (the $n!$ accounts for reorderings inside the cube $[0,t]^n$).

With $T_n(t) = integral_(Delta_t^n) A(s_1) dots A(s_n) dif s_n dots dif s_1$ and a submultiplicative matrix norm with $||A(s)|| <= M$ on $[0,t]$,
$ ||T_n(t)|| <= integral_(Delta_t^n) ||A(s_1)|| dots ||A(s_n)|| dif s_n dots dif s_1 <= M^n op("vol")(Delta_t^n) = (t M)^n / n! , $
so $sum_n ||T_n(t)||$ converges (ratio test / comparison to $exp(t M)$). The factorial and exponential bound come from the simplex.

Summing over permutations $sigma in S_n$ relates the ordered integral to an $n$-fold product of single integrals:
$ sum_(sigma in S_n) integral_(Delta_t^n) A(s_(sigma(1))) dots A(s_(sigma(n))) dif s_n dots dif s_1
  = (integral_0^t A(s) dif s)^n . $

*Example.* For $frac(d vec(y), d t) = A(t) vec(y)$ with
$ A(t) = mat(0, t, 0; 0, 0, t^2; 0, 0, 0) , $
one solves row-by-row from the bottom: $y_3 = c$, $y_2 = t^3/3 c + d$, $y_1 = t^5/15 c + t^2/2 d + e$, matching
$ T_1(t) = integral_0^t A(s) dif s = mat(0, t^2/2, 0; 0, 0, t^3/3; 0, 0, 0) , quad
   T_2(t) = mat(0, 0, t^5/15; 0, 0, 0; 0, 0, 0) . $

This series is the #underline("time-ordered exponential") acting on $vec(y)_0$:
$ vec(y)(t) = cal(T)_("exp")(A)(t) , vec(y)_0 . $

=== Existence and uniqueness

#underline("Theorem.") Given initial time $t=a$ and $vec(c) in RR^n$, there is a unique solution $vec(y)(t)$ to $frac(d vec(y), d t) = A(t) vec(y)(t)$ with $vec(y)(a) = vec(c)$.

#underline("Proof.") Integrating from $a$ to $t$ gives $vec(y)(t) = vec(c) + integral_a^t A(s) vec(y)(s) dif s$, i.e. a fixed point of $(T vec(y))(t) = vec(c) + integral_a^t A(s) vec(y)(s) dif s$. Existence follows from the Picard series above (replace $0$ by $a$ in the integration domain). 

For uniqueness, if $vec(y)_1, vec(y)_2$ share the same initial data, then $vec(z) = vec(y)_1 - vec(y)_2$ satisfies $vec(z)(a)=0$ and $vec(z)(t) = integral_a^t A(s) vec(z)(s) dif s$; iterating forces $vec(z)=0$. $square$

=== Fundamental solution and the flow matrix

To transport from time $a$ to time $t$ with initial state $vec(c)$ at $a$, solve with $vec(y)(a) = vec(c)$ and evaluate at $t$: $vec(y)(t) = g(t) vec(c)$ where $g$ is the #underline("fundamental solution") with $g(a) = "id"$ and $frac(d g, d t) = A(t) g(t)$.

Let $vec(y)_i$ be the solution for $vec(c) = vec(e)_i$ (standard basis), assuming $vec(y)_1(a), dots, vec(y)_n(a)$ are linearly independent. For $vec(c) = sum_i c_i vec(e)_i$, superposition gives $vec(y) = sum_i c_i vec(y)_i$. Assembling columns,
$ vec(y)(t) = (vec(y)_1 | vec(y)_2 | dots | vec(y)_n) vec(c) = g(t) vec(c) , quad g: RR -> G L_n(RR) . $
Then $frac(d g, d t) = (A vec(y)_1 | dots | A vec(y)_n) = A g$. In the Picard series notation one writes $g(t) = T(t)$ for that fundamental solution with $g(a) = "id"$.

=== Parallel transport as a universal fundamental solution

For each initial time $a$ there is $g_a in G L(n)$ with $frac(d g_a, d t) = A g_a$ and $g_a(a) = "id"$. To package all initial times at once, the #underline("parallel transport") (or universal fundamental solution) is the unique smooth
$ P: RR times RR -> G L(n) $
such that
$ frac(partial P(t, s), partial t) = A(t) P(t, s) , quad P(t, t) = "id" . $
Necessarily $P(t, s) P(s, r) = P(t, r)$ (cocycle / homomorphism law). If $g_a$ is the fundamental solution with $g_a(a) = "id"$, then $P(t, s) = g_a(t) g_a(s)^(-1)$ (independent of which $a$ is used to build $g_a$).

#underline("Proof"): $P(t,s)P(s,r)=P(t,r)$. Set $g_1(t) = P(t,s)P(s,r)$ and $g_2(t) = P(t,r)$. Both solve $frac(d g_i, d t) = A(t) g_i$, and $g_1(s) = P(s,s)P(s,r) = P(s,r) = g_2(s)$, so $g_1 = g_2$ by uniqueness for linear ODEs.

Solving $vec(y)' = A vec(y)$ produces a homomorphism $P: "Pair"(RR) -> G L(n)$. One can package this as operators
$ cal(I): C^infinity (RR, "Mat"(n)) -> "Hom"("Pair"(RR), G L(n)) , quad
   cal(D): "Hom"("Pair"(RR), G L(n)) -> C^infinity (RR, "Mat"(n)) $
with $cal(D)(phi)(t) = frac(partial, partial t) phi(t, a)$ for fixed $a$ (or the infinitesimal generator of $t mapsto phi(t, s)$), and $cal(I)$ built from parallel transport. One checks $cal(I) compose cal(D) = "id"$ and $cal(D) compose cal(I) = "id"$ in the appropriate categories (on suitably nondegenerate / smooth data).

=== Groupoids

A #underline("groupoid") $G arrow.double X$ consists of a set of objects $X$, a set of arrows $G$, source and target maps $s, t: G -> X$, partially defined multiplication
$ m: G^((2)) -> G , quad G^((2)) = { (g_1, g_2) in G times G | s(g_1) = t(g_2) } , $
and axioms: $t(g_1 g_2) = t(g_1)$, $s(g_1 g_2) = s(g_2)$, associativity, identities, and inverses.

*Example (pair groupoid).* $"Pair"(X) = X times X$ with an arrow $(a, b)$ drawn $a arrow.l^( (a,b) ) b$ so that $t(a,b) = a$ and $s(a,b) = b$. Composition is
$ (a, b)(b, c) = (a, c) , $
well-defined only when the target of the second factor matches the source of the first. Identities are $e(x) = (x, x)$; inverses are $(a, b)^(-1) = (b, a)$.

For $X = RR$, parallel transport yields a #underline("groupoid homomorphism")
$ P: "Pair"(RR) -> G L(n) $
with $P(x, y) P(y, z) = P(x, z)$ and $P(x, x) = "id"$: each arrow in time carries a matrix, and composition of arrows multiplies matrices.

A subgroupoid $R arrow.double X$ of $"Pair"(X)$ is exactly an #underline("equivalence relation") on $X$: reflexivity $(x, x) in R$, symmetry $(x, y) in R => (y, x) in R$, and transitivity. Thus groupoids unify groups and equivalence relations.

*Action groupoid sketch.* On a grid one can form arrows $(w, (n,m))$ with translation of $w$; composition is an example of an action groupoid. A special case is $RR times.r RR$ acting on $RR$, isomorphic to $"Pair"(RR)$, with $(v, x+u) dot (u, x) = (v+u, x)$ when endpoints match.


=== Gauge transformations

Given $frac(d y, d t) = A(t) y$ and a smooth $g: RR -> G L(n)$, set $y(t) = g(t) z(t)$. Then
$ g z' + g' z = A g z quad ==> quad z' = (g^(-1) A g - g^(-1) g') z . $
Write $B = g^(-1) A g - g^(-1) g'$. Two systems $y' = A y$ and $z' = B z$ are #underline("gauge equivalent") if $B$ arises from some $g$ in this way.

The $G L(n)$ action on coefficient paths is often written
$ B = A * g := g^(-1) A g - g^(-1) frac(d g, d t) . $
If $B = 0$ then $z$ is constant and $y(t) = g(t) vec(c)$ exhibits $g$ as a fundamental solution. A second transport $Psi$ is related to $Phi$ by
$ Psi(t, b) = g(t)^(-1) Phi(t, b) g(b) . $

On the line, every linear system is gauge trivial: choose $g$ solving $g' = A g$ so that $A * g = 0$. With the constant homomorphism $Phi_0(a, b) = "id"$ and general $Psi$, define $g(t) = Psi(t, 0)$; then
$ g(b)^(-1) Psi(b, a) g(a) = Psi(b, 0)^(-1) Psi(b, a) Psi(a, 0) = "id" , $
so $Phi_0$ and $Psi$ are gauge-related.

== Connections, PDEs and vector fields

The ODE section above solved $vec(y)' = A(t) vec(y)$ along a single time parameter. We now move to several variables: how to differentiate vector-valued data on $RR^n$, how that becomes a system of PDEs, and how solutions are encoded by parallel transport along paths. Vector calculus in the plane is the model; everything below is written for $RR^k$.

=== Vector fields

Think of a vector field as an arrow attached to each point of space. To act on a scalar function we only need its directional derivative.

Smooth functions on $RR^k$:
$ C^infinity (RR^k) = { f : RR^k -> RR } . $

Vector fields on $RR^k$:
$ frak(X)(RR^k) = { a_1(x) partial_(x_1) + dots + a_k(x) partial_(x_k) } . $

A vector field assigns to every point a tangent vector:
$ X : RR^k -> RR^k . $
The domain $RR^k$ means points; the codomain $RR^k$ means tangent directions. So at $(x,y)$ the field might be $(a(x,y), b(x,y))$ a concrete direction, not an operator symbol alone.

We differentiate along a vector field: $X(f)$ is the rate of change of $f$ as you move in the direction $X$ points. For $f in C^infinity (RR^k)$,
$ X(f) = (frac(partial f, partial x_1), dots, frac(partial f, partial x_k)) dot (a_1, dots, a_k) $
$ = a_1 frac(partial f, partial x_1) + dots + a_k frac(partial f, partial x_k) . $

So $frak(X)(RR^k)$ is a module over $C^infinity (RR^k)$ with basis $partial_(x_1), dots, partial_(x_k)$:
$ frak(X)(RR^k) = C^infinity (RR^k) partial_(x_1) plus.o dots plus.o C^infinity (RR^k) partial_(x_k) . $

The map $(V, f) mapsto V(f)$ satisfies:
#list(
  [$V(f + g) = V(f) + V(g)$,],
  [$V(f g) = V(f) g + f V(g)$ (Product rule).]
)

The basis vectors $partial_(x_i)$ satisfy $partial_(x_i) = frac(partial, partial x_i)$, and as maps $RR^k -> RR^k$,
$ partial_(x_i) : (x_1, dots, x_k) mapsto (0, dots, 1, dots, 0) $
with a $1$ in the $i$-th slot. So $partial_(x)$ is “move infinitesimally in the $x$-direction,” and a general field is a linear combination of such directions with smooth coefficients.

=== Flow of a vector field

A vector field is a recipe for motion. Follow the arrows: the trajectory $gamma(t)$ should have velocity $X(gamma(t))$ at each instant. That is the same idea as $vec(y)' = A vec(y)$, but now the right-hand side is dictated by position in space rather than a fixed matrix in time.

Let $gamma : RR -> RR^k$ with $gamma(t) = (x_1(t), dots, x_k(t))$.

We want the curve to equal the vector field at every point:
$ frac(d gamma, d t) = X(gamma(t)) , quad gamma(0) = (x_0, dots, y_0) . $

Componentwise,
$ frac(d x_i, d t) = a_i(x_1(t), dots, x_k(t)) . $

The #underline("flow") $phi_t : RR^k -> RR^k$ answers: for every initial condition, where are you after time $t$?
$ phi_t(x_0, dots, y_0) = gamma(t) quad "with" gamma(0) = (x_0, dots, y_0) . $

Fix time $t$: $phi_t : RR^k -> RR^k$ is the “move for $t$ seconds” map.
Fix the initial condition: you get a curve — the orbit of a single particle.

Differentiating a function along the flow recovers the vector field:
Then
$ frac(d, d t) f(phi_t(p)) = X(f)(phi_t(p)) . $

*Constant vector field.* $V = a partial_(x) + b partial_(y)$ gives
$ frac(d x, d t) = a , quad frac(d y, d t) = b , $
so $x = a t + x_0$, $y = b t + y_0$, and
$ phi_t(x, y) = (x, y) + t(a, b) . $
Everyone moves at the same speed and direction: straight lines, like wind that never changes.

*Euler vector field.* $X = x partial_(x) + y partial_(y)$ gives
$ frac(d x, d t) = x , quad frac(d y, d t) = y , $
so $x(t) = e^t x_0$, $y(t) = e^t y_0$, and
$ phi_t(x, y) = e^t (x, y) $
(rescaling).
The arrow at $(1,1)$ is larger than at $(0.1, 0.1)$: the field grows with distance from the origin.

Flows compose:
$ phi_s(phi_t(x, y)) = phi_(t+s)(x, y) . $

Vector fields act as generators: $RR$ acts on $RR^k$ by flowing for time $t$.

Do not confuse the two notions. A #underline("vector field") is defined on all of $RR^k$: applying it to $f$ gives another function, $X(f)$. A #underline("tangent vector") at a single point $p$ is a one-time direction; it only records how $f$ changes along a curve through $p$, and the result is a number:
$ T_p X times C^infinity (X) -> RR , quad v(f) = frac(d, d t)|_(t=0) f(gamma(t)) . $

=== Aside: differentiating sections

For a scalar $f$, $f(p)$ and $f(q)$ are numbers in the same $RR$, so $f(p + h e_i) - f(p)$ makes sense. For a section $s$ of a vector bundle, $s(p)$ and $s(p + h e_i)$ live in different fibers — there is no canonical way to subtract them.

Different points $pi^(-1)(p)$ and $pi^(-1)(q)$ are different vector spaces, so one cannot form
$ lim_(h -> 0) frac(s(p + h e_i) - s(p), h) $
without an isomorphism between fibers. You must first #underline("pull back") the value at the moved point to the starting fiber.

Along a path $gamma$ from $p$ to $q$, parallel transport $P(gamma) : E_p -> E_q$ is a system of isomorphisms — the data that tells you how to compare vectors at different points.

For a vector field $X$, let $gamma_h$ be the flow of $X$ (move a small time $h$ along $X$). Define
$ D_X(s)(p) = lim_(h -> 0) frac(P(gamma_h)^(-1)(s(gamma_h(p))) - s(p), h) . $

Read the formula as: flow forward, read $s$ there, transport back, subtract from $s(p)$, divide by $h$.

On the trivial bundle $E = RR^n times RR^k$, every fiber is the same $RR^k$ and the canonical isomorphism is the identity, so
$ D_X(vec(y)) = X(vec(y)) . $

Given a system of isomorphisms, we get
$ D : frak(X)(RR^n) times Gamma(E) -> Gamma(E) , quad (X, s) mapsto D_X(s) . $

#list(
  [$D_X(s_1 + s_2) = D_X(s_1) + D_X(s_2)$,],
  [$D_X(f s) = f D_X(s) + X(f) s$ (product rule),],
  [$D_(f X + g Y)(s) = f D_X(s) + g D_Y(s)$.]
)

If $D_X(s) = 0$, then $s(gamma_t(p)) = P(gamma)(s(p))$ — the section is #underline("constant") along the flow: it only changes because you are comparing fibers, not because the section genuinely varies in the fiber direction.

The operator $nabla$ below packages the same idea using differential forms instead of flows.

=== One-forms and duality

A vector field is an operator on functions: $X mapsto X(f) in C^infinity (RR^m)$. A one-form is the dual kind of object: it takes a vector field and returns a function. Writing $chevron.l alpha, X chevron.r$ for this pairing, the output is always in $C^infinity (RR^m)$.

$ Omega^1(RR^m) = "Hom"_(C^infinity )(frak(X)(RR^m), C^infinity (RR^m)) . $

Dual basis $d x^1, dots, d x^m$:
$ chevron.l d x^i, partial_(x_j) chevron.r = delta_(i j) . $

Any one-form is
$ alpha = sum_i alpha_i d x^i . $

Pairing:
$ chevron.l alpha, X chevron.r = alpha(X) . $

For $f in C^infinity  (RR^m)$,
$ d f = sum_i frac(partial f, partial x_i) d x^i , $
and
$ chevron.l d f, X chevron.r = X(f) . $
So the differential $d f$ is the one-form that encodes all directional derivatives of $f$ at once.

=== Exterior derivative and graded algebra

Higher-degree forms measure “signed volume” in several directions. The exterior derivative $d$ is the only natural way to differentiate a form while increasing degree.

$ d : Omega^r (RR^m) -> Omega^(r+1)(RR^m) $

#list(
  [$d(alpha + beta) = d alpha + d beta$,],
  [$d(alpha beta) = d alpha beta + (-1)^r alpha d beta$ for $alpha in Omega^r$,],
  [$d^2 = 0$.]
)

For $f$ on $RR^2$,
$ d^2 f = d(frac(partial f, partial x) d x + frac(partial f, partial y) d y) = 0 $
by equality of mixed partials and antisymmetry. You cannot get a nonzero $2$-form from a single function — only from something that already has a “twist” in the data.

$(Omega^bullet(RR^m), d)$ is a commutative graded differential algebra: forms of all degrees, wedge product, and $d$ tying them together.

$ d x^i d x^j = - d x^j d x^i , quad d x^i d x^i = 0 . $

Basis of $Omega^r(RR^m)$: $d x^(i_1) dots d x^(i_r)$ with $i_1 < dots < i_r$.

$ dim Omega^r (RR^m) = binom(m, r) . $

=== The $RR^3$ vector-calculus picture

In three dimensions we can draw arrows and regions, so the abstract spaces $Omega^r$ have familiar names from multivariable calculus.

In $RR^3$, use
$ Omega^1(RR^3) equiv frak(X)(RR^3) , $
$ Omega^2(RR^3) equiv frak(X)(RR^3) , $
$ Omega^3(RR^3) equiv C^infinity  (RR^3) . $

Basis identifications:
#list(
  [$d x mapsto partial_(x)$, $d y mapsto partial_(y)$, $d z mapsto partial_(z)$,],
  [$d x d y mapsto partial_(z)$, $d y d z mapsto partial_(x)$, $d x d z mapsto partial_(y)$,],
  [$d x d y d z mapsto 1$.]
)

Under this identification, $d$ is grad, curl, div:
$ C^infinity (RR^3) ->^"grad" frak(X)(RR^3) ->^"curl" frak(X)(RR^3) ->^"div" C^infinity (RR^3) . $

So
$ "curl"("grad" f) = 0 , quad "div"("curl" V) = 0 . $

=== Pullback and integration

Change of variables in integration is really “pull the form back, then integrate in the new coordinates.”

For smooth $F : U -> V$,
$ F^* : Omega^bullet (V) -> Omega^bullet (U) . $

#list(
  [$F^* : Omega^i (V) -> Omega^i (U)$ (preserves degree),],
  [$F^*(alpha_1 + alpha_2) = F^* alpha_1 + F^* alpha_2$,],
  [$F^*(alpha beta) = F^* alpha F^* beta$,],
  [$d(F^* alpha) = F^*(d alpha)$,],
  [on functions: $F^*(g) = g compose F$.]
)

In coordinates, $F = (F^1, dots, F^n)$ gives
$ F^*(d x^i) = d(F^i) . $

Integrate along a path $gamma : [a, b] -> RR^m$:
$ integral_gamma alpha = integral_a^b gamma^*(alpha) . $

If $alpha = d f$, then
$ integral_gamma d f = f(gamma(b)) - f(gamma(a)) . $

If $F$ is an orientation-preserving diffeomorphism,
$ integral_(F(U)) omega = integral_U F^* omega . $
If $F$ reverses orientation, there is a minus sign. The wedge product remembers orientation; the absolute value of the Jacobian in ordinary calculus forgets it.

=== Connection

Ordinary partial derivatives $partial_(x_i) vec(y)$ compare $vec(y)$ at nearby points of $RR^n$ as if they lived in the same $RR^k$. A connection modifies that comparison using matrices $A_i$ — the same matrices that appear in the PDE system.

Choose
$ alpha = sum_(i=1)^n A_i d x^i in Omega^1(RR^n) times "End"(RR^k) , $
writing each $A_i$ as a matrix-valued coefficient.

Connection:
$ nabla = d - alpha . $
So $nabla$ is “exterior derivative, minus a correction that depends on the section itself.”

Total derivative on a section $vec(y)$:
$ nabla : C^infinity (RR^n, RR^k) -> Omega^1(RR^n) times RR^k , quad vec(y) mapsto nabla vec(y) . $

$ nabla vec(y) = d vec(y) - sum_i A_i d x^i vec(y) . $

Derivative along a vector field $X = sum_i f_i partial_(x_i)$:
$ nabla_X(vec(y)) = chevron.l nabla vec(y), X chevron.r . $

Along coordinate fields:
$ nabla_(partial_(x_i)) vec(y) = nabla_i vec(y) = frac(partial vec(y), partial x_i) - A_i vec(y) . $

Product rule:
$ nabla(f vec(y)) = f nabla(vec(y)) + d f vec(y) . $

For $X = sum_i f_i partial_(x_i)$,
$ chevron.l nabla vec(y), X chevron.r = X(vec(y)) - sum_i f_i A_i vec(y) = nabla_X(vec(y)) . $
The term $X(vec(y))$ is the naive directional derivative; the subtracted term is the connection’s correction.

=== Systems of PDE

We now write the flatness condition $nabla vec(y) = 0$ in coordinates. This is a coupled system: each partial of each component of $vec(y)$ is determined by the values of all components.

$ vec(y) in C^infinity  (RR^n, RR^k) $ — smooth maps $RR^n -> RR^k$.

Input: $A_1, dots, A_n in C^infinity (RR^n, M_(k times k))$.

$ nabla vec(y) = 0 $
$ <=> $
$ nabla_(partial_(x_i)) vec(y) = 0 quad forall i $
$ <=> $
$ frac(partial vec(y), partial x_i) = A_i(x) vec(y) quad forall i . $

*Systems of PDE.* For each $i$,
$ frac(partial vec(y), partial x_i) = A_i(x) vec(y) . $

Componentwise, for each $j$,
$ frac(partial y_j, partial x_i) = sum_ell (A_i)_(j ell) y_ell . $

Take the differential of $vec(y)$ — a column of one-forms:
$ d vec(y) = mat(d y_1; dots; d y_k) . $
Each entry is a one-form; the system says how those one-forms are related to $vec(y)$ itself.

=== Parallel transport from the connection

Integrating the connection along a path produces a matrix that transports vectors from the start fiber to the end fiber. This is the multi-variable analogue of the fundamental solution $P(t,s)$ from the ODE section.

Choose $alpha = sum_i A_i d x^i$.

$ nabla = d - alpha . $

Integrate along paths to get
$ P : C^infinity  ([0, 1], RR^n) -> G L(k) . $

#list(
  [(i) $P$ is parametrization independent,],
  [(ii) $P(gamma) = "id"$ if $gamma$ is constant,],
  [(iii) $P(eta star gamma) = P(eta) P(gamma)$,],
  [(iv) $P(gamma^(-1)) = P(gamma)^(-1)$.]
)

Parallel transport does not see backtracking:
$ P(lambda star eta star eta^(-1) star gamma) = P(lambda star gamma) . $

Along a path $gamma$, pullback gives $gamma^*(nabla) = d - B(t) d t$ with
$ frac(d u, d t) = B(t) u , quad B(t) = sum_i A_i(gamma(t)) dot gamma_i(t) . $
Along the path, the ODE is one-dimensional in parameter $t$; the matrices $A_i$ enter only through the velocity $dot gamma$.

=== Thin homotopy

Two paths may look different as functions $[0,1] -> RR^n$ but carry the same parallel transport. We quotient out the differences that $P$ cannot see.

Put an equivalence relation on $C^ infinity([0, 1], RR^n)$ generated by:
#enum(
  [change of parametrization — consider only the image of the path,],
  [cancellation of backtracks — e.g. if $p = lambda star eta star eta^(-1) star gamma$ then $p ~ lambda star gamma$.]
)

$ pi_1^("thin")(RR^n) = C^infinity ([0, 1], RR^n) slash tilde . $

#underline("Thm.") $pi_1^("thin")(RR^n) arrow.double RR^n$ is a groupoid.

Source and target:
$ s([gamma]) = gamma(0) , quad t([gamma]) = gamma(1) . $

Partial multiplication when endpoints match:
$ pi_1^("thin")(RR^n) times_(RR^n) pi_1^("thin")(RR^n) -> pi_1^("thin")(RR^n) , $
$ ([eta], [gamma]) mapsto [eta star gamma] . $

$ P : pi_1^("thin")(RR^n) -> G L(k) $ is a groupoid homomorphism — this is the system of ODEs we needed.

The homomorphism $pi_1^("thin")(RR^n) -> "Pair"(RR^n)$ sends a path to its endpoints $(gamma(0), gamma(1))$. Parallel transport is really a functor on this groupoid, not on raw loops with backtracking.

=== Path dependence and curvature

Does $P$ depend only on where the path starts and ends, or on the route taken? On the line, time-ordering forced us to respect order; in several variables, #underline("curvature") measures failure of path independence.

$ "Pair"(RR^n) = RR^n times RR^n $ — starting and ending points $(q_1, q_2)$.

To know whether transport depends only on endpoints: is there a homomorphism $P : "Pair"(RR^n) -> G L(k)$?

$ alpha $ is what determines the connection. On a rectangle in $(t, s)$,
$ alpha = A(t, s) d t + B(t, s) d s . $

Transport around the loop $(0,0) -> (t_1, 0) -> (t_1, s_1) -> (0, s_1) -> (0,0)$:
$ M = P(c)^(-1) P(d)^(-1) P(b) P(a) . $

If transport is path independent, $M = "id"$ $->$ going around the small rectangle returns you to the same linear map.

Walk around the rectangle: go along $a$, then $b$, then $d$, then $c$. The defect $M$ is how much you fail to return to the identity. This measures path dependence. At $(0, 0)$:
$ P = "id" , quad frac(partial P, partial t)(0,0) = 0 , quad frac(partial P, partial s)(0,0) = 0 . $

Taylor expansion:
$ P(lambda_(t,s)) = "id" + F(t,s) + "higher orders" . $

The mixed partial derivative matches $d alpha + [alpha, alpha]$ on $d t d s$.

Defn. If $nabla = d - alpha$, curvature is
$ F^nabla = d alpha - frac(1, 2) [alpha, alpha] in Omega^2 times "End"(RR^k) . $

#underline("Curvature is path dependence.")

#list(
  [If $P$ depends only on endpoints, then $nabla$ is flat $=> F^nabla = 0$.],
  [Thm. Converse: if $F^nabla = 0$, then $P$ depends only on endpoints.],
)

Flat connections correspond to paths that depend only on endpoints — the same phenomenon as commuting matrices giving a simple exponential, but now detected by small loops in the base space.

=== Constant sections

A #underline("constant") section is one whose covariant derivative vanishes: it does not change in the fiber direction once parallel transport is taken into account.

If $nabla_(partial_(x_i)) vec(y) = 0$ for all $i$, the section is constant.

Solving $nabla vec(y) = 0$ is the same problem as finding parallel sections. To solve the system of PDEs and isomorphisms: find a basis $vec(y)_1, dots, vec(y)_k$ of constant sections. Then
$ P(gamma)(sum a_i vec(y)_i(p)) = sum a_i vec(y)_i(q) . $

Conversely, if we find the system of isomorphisms, we get the constant sections.

From the trivial vector bundle, the canonical system of isomorphisms is the identity, which gives $D_X(vec(y)) = X(vec(y))$ when $D_X = 0$ — ordinary directional derivatives, with no connection correction.

The signature of a path (below) is exactly the parallel transport of a connection built from non-commuting symbols $z_i$.

== Signature

Fix non-commuting symbols $z_1, dots, z_n$ and the matrix-valued one-form
$ alpha = sum_(i=1)^n z_i d x^i . $

For a $C^1$ path $gamma : [0, 1] -> RR^n$, the #underline("signature") of $gamma$ is the parallel transport of $gamma$ along the connection $nabla = d - alpha$.

Write $S(gamma)$ as a sum over words in the non-commutative polynomial ring:
$ S(gamma) = sum_w S_w(gamma) , w in RR<<z_1, dots, z_n>> , $
where each coefficient $S_w (gamma)$ is a real number and $w$ runs over words $z^(i_1) dots z^(i_k)$.

The level-$k$ coefficients are the iterated integrals
$ S^(i_1, dots, i_k)(gamma)
  = integral_(0 <= s_1 <= dots <= s_k <= 1)
  gamma_(i_k)^' (s_k) dots gamma_(i_1)^' (s_1)
  dif s_1 dots dif s_k . $

So
$ S(gamma) = 1 + sum_(k=1)^infinity sum_(i_1, dots, i_k) S^(i_1, dots, i_k)(gamma) , z^(i_1) dots z^(i_k) . $

=== A primer: iterated integrals

A path $X : [a, b] -> RR^d$ has components $X_t = (X_t^1, dots, X_t^d)$.

The first signature level is the increment:
$ S(X)_(a, t)^i = integral_a^t d X_s^i = X_t^i - X_a^i . $

Higher levels are iterated integrals on the simplex $a < t_1 < dots < t_k < t$:
$ S(X)_(a, t)^(i_1, dots, i_k) = integral_(a < t_1 < dots < t_k < t) d X_(t_1)^(i_1) dots d X_(t_k)^(i_k) . $

Equivalently, build by recursion:
$ S(X)_(a, t)^(I, i) = integral_a^t S(X)_(a, s)^I d X_s^i . $

The signature $S(X)_(a, b)$ is the collection
$ (1, S^1, dots, S^d, S^(1, 1), dots, S^(i_1, dots, i_k), dots) . $

*Example.* For $X_t = (3+t, (3+t)^2)$ on $[0, 5]$,
$ S^1_(0, 5) = 5 , quad S^2_(0, 5) = 55 , quad S^(1, 1)_(0, 5) = 25/2 . $

=== Basic properties
#list(
  [*Homomorphism / concatenation:* $S(gamma_1 star gamma_2) = S(gamma_1) S(gamma_2)$.],
  [*Reversal:* $S(gamma^(-1)) = S(gamma)^(-1)$.],
  [*Reparametrization invariance:* orientation-preserving reparametrizations do not change $S$.],
  [*Translation invariance:* adding a constant vector to $gamma$ does not change $S$ because only derivatives of coordinates appear.]
)

Hence $S$ descends to a homomorphism
$ S: pi_1^("thin")(RR^n) -> RR<<z_1, dots, z_n>> . $

=== First levels
The first nontrivial level is displacement:
$ S^1(gamma) = integral_0^1 gamma^' (s) dif s = gamma(1) - gamma(0) . $

The second level records ordered area information (Levy area in 2D through the antisymmetric part).

For a straight-line path $gamma(t) = gamma(0) + t v$ with $v = sum_i v_i e_i$,
$ S(gamma) = exp(sum_i v_i z_i) , $
so signatures contain the exponential model as a special case.

At level $2$ in $RR^2$, split the quadratic part into symmetric and antisymmetric pieces:
$ S^(i, j) = frac(1, 2)(S^(i, j) + S^(j, i)) + frac(1, 2)(S^(i, j) - S^(j, i)) . $
The antisymmetric part is the #underline("Levy area"); there are $binom(d, 2)$ such areas in $RR^d$.

=== Chen's identity

#underline("Thm (Chen).") $S$ is injective on $pi_1^("thin")(RR^n)$ modulo translation: the signature of a path determines the path up to reparametrization, backtracking cancellation, and translation.

Equivalently, $S(gamma_1 star gamma_2) = S(gamma_1) S(gamma_2)$ and the kernel is trivial on reduced paths.

=== Controlled differential equations

A controlled differential equation has the form
$ d Y_t = V(Y_t) d X_t , quad Y_a = y , $
with driving path $X_t$ and vector fields $V_i$.

Picard iteration gives
$ Y_t^0 = y , quad Y_t^n = y + sum_(i=1)^d integral_a^t V_i(Y_s^(n-1)) d X_s^i . $

Expanding,
$ Y_t = y + sum_(k=1)^infinity sum_(i_1, dots, i_k) V_(i_k)(dots V_(i_1)(y) dots) integral_(a < t_1 < dots < t_k < t) d X_(t_1)^(i_1) dots d X_(t_k)^(i_k) . $

So $X_t$ is the input path, $Y_t$ is the system response, and the iterated integrals in the signature are the universal coefficients. If two paths have the same signature, they drive the same response:
$ S(X)_(a, t) = S(tilde(X))_(a, t) quad => quad Y_t = tilde(Y)_t . $

=== Tensor algebra

Let $V$ be spanned by $z_1, dots, z_d$.

$ T(V) = plus.big_(k=0)^infinity V^(times.o k) = RR chevron.l z_1, dots, z_d chevron.r $
with non-commutative multiplication (concatenation of words).

The completion is formal power series:
$ overline(T(V)) = RR<<z_1, dots, z_d>> . $

Dual space: $(T(V))^* = T(V^*)$. A word $Z_I = z^(i_1) dots z^(i_k)$ pairs with its dual basis element $X_I$ by
$ chevron.l Z_I, X_J chevron.r = delta_(I, J) . $

Extracting a signature component is a linear functional:
$ S^I(gamma) = chevron.l S(gamma), X_I chevron.r = chevron.l sum_J S^J(gamma) Z_J, X_I chevron.r . $

Schematically, a path in $V$ maps under Sig to $overline(T(V))$, and pairing with $X_I$ extracts the real coefficient $S^I(gamma)$.

=== Shuffle product

On the dual space $T(V^*)$, define the #underline("shuffle product") by interleaving words while preserving the internal order of each factor. Write $p op("shuf") q$ for the shuffle of $p$ and $q$.

*Example in $RR^2$:*
$ z_1 op("shuf") z_1 = 2 z^(1, 1) , quad z_1 op("shuf") z_2 = z^(1, 2) + z^(2, 1) . $

The shuffle algebra $(T(V^*), op("shuf"))$ is dual to the coproduct on $T(V)$:
$ Delta : T(V) -> T(V) times.o T(V) , quad Delta(Z_I) = sum_(J plus L = I) Z_J times.o Z_L . $

Pairing gives
$ chevron.l p op("shuf") q, s chevron.r = chevron.l p times.o q, Delta(s) chevron.r . $

So multiplying functions on paths corresponds to shuffling their coordinate functionals.

=== Shuffle product identity

For multi-indices $I$ and $J$, let $op("shuf")(I, J)$ denote the set of shuffles of $I$ and $J$ — all ways to interleave the two index sequences while keeping each sequence in order.

#underline("Shuffle product identity.")
$ S^I(gamma) S^J(gamma) = sum_(K in op("shuf")(I, J)) S^K(gamma) . $

Equivalently on words,
$ X_I op("shuf") X_J = sum_(K in op("shuf")(I, J)) X_K . $

So $S^I$ is a function on paths, and multiplying two signature functionals shuffles their indices.

*Example 1.* $S^1 = 5$ and $S^2 = 55$:
$ S^1 S^2 = 5 dot 55 = 275 = S^(1, 2) + S^(2, 1) . $

*Example 2.* One coordinate against itself:
$ z_1 op("shuf") z_1 = 2 z^(1, 1) quad => quad S^1(gamma) S^1(gamma) = 2 S^(1, 1)(gamma) . $

For the first coordinate increment $Delta X^1 = gamma^1(1) - gamma^1(0)$,
$ S^(1, 1)(gamma) = frac((Delta X^1)^2, 2) . $

*Example 3.* From the primer path $X_t = (t, 6t + t^2)$ on $[0, 5]$:
$ S^1 = 5 , quad S^2 = 55 , quad S^(1, 2) = 475/3 , quad S^(2, 1) = 350/3 , $
and $S^1 S^2 = 275 = S^(1, 2) + S^(2, 1)$ checks.

Also $S^2 S^2 = 55^2 = 3025 = 2 S^(2, 2)(gamma)$, since $op("shuf")((2), (2))$ has one word with coefficient $2$.

*Proof sketch.* $S(gamma)$ is #underline("group-like"): $Delta(S(gamma)) = S(gamma) times.o S(gamma)$. Then
$ S^I(gamma) S^J(gamma) = chevron.l X_I times.o X_J, S(gamma) times.o S(gamma) chevron.r $
$ = chevron.l X_I times.o X_J, Delta(S(gamma)) chevron.r $
$ = chevron.l X_I op("shuf") X_J, S(gamma) chevron.r $
$ = sum_(K in op("shuf")(I, J)) S^K(gamma) . $

#rect[
  The map $S^dot$ from the shuffle algebra $(T(V^*), op("shuf"))$ to functions on paths is a #underline("homomorphism"):
  $ S^dot (X_I op("shuf") X_J) = S^I(gamma) S^J(gamma) = sum_(K in op("shuf")(I, J)) S^K(gamma) = S^dot (sum_(K in op("shuf")(I, J)) X_K) . $
  Shuffling words turns into multiplying their signature functionals.
]

=== Group-like and primitive elements

In $overline(T(V))$:

#list(
  [*Primitive* $L(V)$: $Delta(p) = p times.o 1 + 1 times.o p$. These are Lie polynomials — commutators $[a, b] = a b - b a$ satisfy the Jacobi identity.],
  [*Group-like* $G(V)$: $Delta(g) = g times.o g$. Signatures live here: $S(gamma) in G(V)$.],
)

If $p in L(V)$ then $exp(p) in G(V)$, since $Delta(e^p) = e^(p times.o 1 + 1 times.o p) = e^p times.o e^p$.

Infinitesimally along a path,
$ frac(d S_t, d t) = dot(gamma)(t) S_t , quad S_0 = 1 , $
with $dot(gamma)(t) in V subset L(V)$ primitive. So $d log S = dot(gamma)$ and $S_t = exp(integral dot(gamma))$ along the path.

=== Polynomials vs signatures

Polynomials $1, x, x^2, dots$ are functions of a number $x$.

Signature levels $1, S^i, S^(i, j), dots$ are functions of a path.

The shuffle product makes products of signature functionals into linear combinations of higher signature levels — so non-linear functions of low-order terms become linear in higher terms.

=== Log signature

The log-signature $log S(gamma) in L(V)$ lies in the free Lie algebra — a linear subspace of $overline(T(V))$ without the redundancy of $G(V)$.

$ log S(gamma) = sum_(k=1)^infinity frac((-1)^(k+1), k) (S(gamma) - 1)^(times.o k) . $

For a straight-line path, $S(gamma) = exp(sum_i v_i z_i)$, so $log S(gamma) = sum_i v_i z_i$.

Lyndon words (or a Hall basis) give a minimal set of coordinates for $L(V)$. Generators of the shuffle algebra pair with a basis of the Lie algebra.

Time reversal: $S(gamma^(-1)) = S(gamma)^(-1)$ in the shuffle group; finding the inverse is like inverting a power series under the shuffle product.

=== Expected signatures and moments

For a random path $gamma$, the #underline("expected signature") is
$ bb(E)[S(gamma)] = sum_I bb(E)[S^I(gamma)] X_I . $

Component-wise, $bb(E)[S^I(gamma)]$ is a real number for each multi-index $I$.

This is the path analogue of moments: for a real random variable, $bb(E)[X^k]$ encodes the distribution; for a stochastic process, the expected signature encodes the law of the path (under standard regularity). Linear functionals $ell(S) = chevron.l ell, S chevron.r$ on signatures play the role of moment functionals.

=== Stone–Weierstrass and approximation

The signature levels $S^I(gamma)$, together with the shuffle product, span an algebra of functions on path space (after thin homotopy and fixing a truncation depth).

By Stone–Weierstrass, this algebra is dense among continuous functions on a compact set of paths: any continuous path functional can be approximated by polynomials in signature coordinates — just as ordinary polynomials approximate continuous functions on $[a,b]$ via classical Stone–Weierstrass.

So signatures give a concrete, computable basis for learning functions of paths, in the same spirit as using moments to approximate distributions.
