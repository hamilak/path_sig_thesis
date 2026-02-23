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
  $ f(x) = sum_(n=0)^infinity frac(f^(n)(a), n!)(x-a)^n $
  $ e^u = sum_(n=0)^infinity frac(1,n!)u^n $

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
  $e^(k partial_t) = sum_(n=0)^infinity frac(k^n, n!)(partial_t)^n$\

  $e^(k partial_t)(f(t)) = sum_(n=0)^infinity frac(k^n, n!)(partial_t)^n (f(t))$\

  $= sum_(n=0)^infinity frac(f^n (t), n!)k^n = f(t+k)$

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
