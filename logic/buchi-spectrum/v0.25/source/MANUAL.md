# Replaying the bounded-shift spectrum experiments

A sentence is fixed **before** the base is supplied. Neither generator takes a base argument.
The paper is in PAPER.zh.md. These programs test arithmetic constructions, not
the unbounded-space theorem or the consistency of PA. They use only Python's
standard library. They were run with CPython 3.12; keep assertions enabled.

    bash replay.sh

It verifies SHA-256 hashes, then reruns the tests in a disposable empty directory.
The full stdout transcript there must equal expected.txt byte for byte. No network
or third-party packages are needed. The generator and parser also work separately:

    python3 -BS sentence.py 2 1 1 > my-matrix.json
    python3 -BS audit.py < my-matrix.json
    python3 -BS sentence.py 3 2 1 --even | python3 -BS audit.py
    python3 -BS polar.py | python3 -BS audit.py
    python3 -BS polar.py --promote 3 2 1 | python3 -BS audit.py

## Representation

A JSON document has exactly three fields. The domain of every bound variable
is the natural numbers with zero. Prefixes start with exists.

* prefix: ordered pairs ["exists" or "forall", list of indices of variable nodes].
* nodes: zero-based, topologically ordered tuples, written as JSON lists.
* root: index of the quantifier-free Boolean matrix. A node is ["var",name],
  ["0"], ["1"], ["+",a,b], ["=",a,b], ["<=",a,b], ["V",a,b],
  ["D",x,y], ["not",u], ["and",u,...] or ["or",u,...]. The latter two have
  at least one operand. Except for names, all operands are earlier node indices.

V(a,b) means b is the greatest power of the current base dividing a, with
V(0,b) true exactly when b=0. D(x,y) means y equals the current base times x.
There are **no** quantifier-bearing opcodes, arithmetic macros, user filters,
integer literals apart from 0 and 1, or lookups. audit.py checks the syntax,
the type and binding of every name, and that both arguments of every D belong
to the innermost block. It counts occurrences in the expanded matrix, not just
the shared DAG, and computes sign by pushing negations conceptually to atoms
in the final exported matrix. "charged" means positive for an innermost exists,
negative for an innermost forall; all other uses cost zero in Theorem 2.

## Three construction paths

1. sentence.py R M C produces one concrete formula using R alternating blocks
   and M charged D atoms in total. For all B>=3 its semantics is nonempty
   tiling of a rectangle of arbitrary positive height and width
   E_{R-2}(C*(B-1)^M). The example generator rejects base two. This restriction
   concerns this particular construction; any fixed finite set of exceptional
   bases can be tested without a shift atom. The default tiles force two
   complementary alternating rows. With --even they additionally enforce
   an even width. With --tiles FILENAME the user may replace the entire
   system: see tiles.json. Horizontal pairs are (left,right), vertical pairs
   are (top,bottom); left/right/top/bottom are allowed individual labels on the
   four edges. Labels are 0 through size-1. Empty tables are permitted.
   The compiler reuses one Delta rather than sharing interfaces informally
   through macros. The default 2,1,1 output is included as example.json.

2. polar.py emits the two-block example with a single positive D, shown
   concretely below. It accepts even binary digit sum, not even integers.
   The literal output is included as parity.json.

3. polar.py --promote R M C transforms the default rectangle into R+1 blocks
   with only one opposite D. The original m shift pairs are no longer shift
   atoms. Their variables stay in their old block, and a fresh pair takes
   over in the innermost block.

## What the positive D example computes

The existential tracks are a fence U and repunit C as in Section 3, the mask
H=C-U, two counter digit tracks lo and hi, and three bit masks parity, bit and
carry. At a valid column p they encode a number z=lo_digit+B*hi_digit, a running
parity bit a, a choice b in {0,1} and a carry e in {0,1}. Start with (z,a)=(B,0).
The unique last column is exactly where z=0 and must have a=0. Before that,
require the parity update a'=a XOR b and z=2z'+b, with primes denoting the
next column q. The two radix-B equations are

    lo_digit + B*e = 2*lo'_digit + b,      hi_digit = 2*hi'_digit + e.

Multiplying each by q=Bp gives the two required transfers Y=BX:

    X = lo_digit*p + e*q - b*p,      Y = 2*lo'_digit*q;
    X = hi_digit*p - e*p,            Y = 2*hi'_digit*q.

The syntax obtains e*q by a two-way case, not by multiplication. A separate
check requires both differences to be nonnegative. All inputs and guard
values are uniquely defined for each legal column. One universal implication
tests either transfer with the very same D. The last column has b=e=0 for
convenience. Thus every accepted trace consists of repeated binary halvings
with its running parity. Conversely this trace fits, as z<=B throughout.
Its spectrum is not eventually periodic: for any proposed period t>0 and
large k, the binary weights of 2^k and 2^k-t are 1 and k-weight(t-1);
varying k contradicts eventual equality of their parities.

## Scope of the tests

* test_rect.py compiles both parities of the last block. On small tables it
  enumerates possible powers and recursive challenge pairs, calculating the
  unique helper variables by the recipes in sentence.py. It rechecks the
  guards and remainders in those assignments against the AST, including the
  signs of nested challenges. A deterministic sample is interpreted a second
  time from the exported JSON by audit.py. All two-row bit paintings are
  tested for the indicated small widths. Other examples isolate incorrect
  markers, track digits, address endpoints, carries, layers and tile checks.
* test_polar.py constructs actual counter traces and mutations, checks the
  relevant transfer equations, and exercises the shared-selector truth table.
* windows.py compares a short-segment deterministic search with a direct oracle
  that retains every last digit tuple. Hidden choices on a whole segment must
  agree; separate segments share only the finite control state and proof mask.
  In particular a conflict in two overlapping two-column windows cannot be
  decided by guessing their common column twice. It tests first-only,
  final-zero-only, simultaneous and impossible cases, exhaustive small words,
  and seeded nondeterministic instances.
* The tests do **not** enumerate arbitrary natural assignments, compute the
  Boolean value of an arbitrary sentence, or run a machine-to-tiles compiler.
  The reduction from general space-bounded machines is the paper argument
  of Section 7. No test here is a formal verification of a universal theorem.
