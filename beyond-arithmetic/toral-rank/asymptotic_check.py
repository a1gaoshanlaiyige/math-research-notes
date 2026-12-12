"""Exact finite checks for ASYMPTOTIC.md. Only the Python standard library."""
from math import comb


def check(test, key):
    if not test:
        raise ArithmeticError(key)


def verify(r):
    P = 2**r
    C = [comb(r, q) for q in range(r+1)]
    k = max(C)
    qrange = range(r+1)
    # Double the centered weight and the absolute value to avoid fractions.
    center = [2*q-r for q in qrange]

    def moment(a):
        return sum(i*b for i, b in zip(center, a))

    def phi(a, shift):
        return sum(abs(i-2*shift)*b for i, b in zip(center, a))

    # Center an even test exactly. Include support beyond both ends.
    sg = [int(i > 0)-int(i < 0) for i in center]
    def sign(a):
        return sum(z*q for z, q in zip(sg, a))
    raw = [abs(z)**4 + 7*abs(z) for z in center]
    avg = sum(x*y for x, y in zip(raw, C))
    def test(a, i):
        return sum(v*(P*(abs(z-2*i)**4+7*abs(z-2*i))-avg)
                   for z, v in zip(center, a))

    cost = [phi(C, i) for i in range(3)]
    delta2 = cost[2]-cost[0]
    check(cost[1]-cost[0] == 2*k and delta2 >= 4*k, (r, "absolute moment"))
    check(2*(r+1)*k*k >= P*P and 2*k <= P, (r, "central mass"))
    # Every nondecreasing sequence is a constant plus nonnegative jumps.
    for j in qrange:
        jump = [C[q] if q >= j else 0 for q in qrange]
        for shift in (1, 2):
            cov = P*phi(jump, shift)-cost[shift]*sum(jump)
            check(abs(cov) <= P*moment(jump), (r, j, shift))

    pages = {"T": 2, "X": 3, "Y": 4, "G": 5, "H": 6, "U": 2, "W": 3, "Z": 4, "V": 2}
    # gamma multiplies the unit and the image of column zero. Treat the
    # constant column and each Betti number as independent coordinates.
    tests = [(a, 0) for a in "cnmls"]
    for name, page in pages.items():
        for q in range(page-1, r+1):
            if name not in "VZH" or 2*q <= r+page-1:
                tests.append((name, q))

    for key in tests:
        label, j = key
        gamma, n, m, ell, s = (int(label == a) for a in "cnmls")
        seq = {name: [0]*(r+1) for name in pages}
        if label in seq:
            seq[label][j] = 1
            if label in "VZH":
                seq[label][r+pages[label]-1-j] = 1
        T, X, Y, G, H, U, W, Z, V = (seq[i] for i in "TXYGHUWZV")
        t, x, y, g, h, u, w, z, v = map(sum, (T, X, Y, G, H, U, W, Z, V))

        def get(a, i):
            return a[i] if 0 <= i <= r else 0

        F2, F3, F4, F5 = [], [], [], []
        for q in qrange:
            F2.append(n*C[q]-gamma*get(C, q+1)-T[q]-X[q]-Y[q]-G[q]-H[q])
            F3.append(m*C[q]-U[q]-W[q]-Z[q]-get(G, r+4-q))
            F4.append(ell*C[q]-get(T, q+1)-V[q]-get(W, r+2-q)-get(Y, r+3-q))
            F5.append(s*C[q]-get(U, q+1)-get(U, r+1-q)-get(X, q+2)-get(X, r+2-q))
        P2 = [n*C[q]-T[q]-X[q]-Y[q] for q in qrange]
        P3 = [m*C[q]-U[q]-W[q] for q in qrange]
        lhs = -m*test(C, 1)-n*test(C, 2)
        rhs2 = (test(V, 0)-test(P2, 2)-test(P3, 1)+test(F4, 0)
                +test(T, 1)-test(T, 2)+test(W, 2)-test(W, 1)+test(Y, 3)-test(Y, 2))
        check(2*lhs == 2*rhs2+test(F5, 0), (r, key, "17"))
        check(sign(T[1:]) == sign(T)-T[(r+1)//2]-T[(r+2)//2], (r, key, "15"))
        f2, f3, f4, f5 = map(sum, (F2, F3, F4, F5))
        a = n*P-gamma*(P-1)
        p2 = (2*m-s)*P
        d2 = gamma*(2*P-r-2)
        R2 = 5*h+8*g+3*z
        check(a == t+x+y+g+h+f2 and m*P == u+w+z+g+f3
              and ell*P == t+v+w+y+f4 and s*P == 2*(u+x)+f5, (r, key, "7"))
        at, ax, ay, au, aw = map(moment, (T, X, Y, U, W))
        b2, b3, b4 = map(moment, (F2, F3, F4))
        check(R2+at+ax+ay+au+aw == d2-b2-b3, (r, key, "8"))
        check(v+4*w+6*y+R2+2*at+ax+au == 2*t+d2-b2-b3-b4, (r, key, "9"))

        def cov(a, i):
            return P*phi(a, i)-cost[i]*sum(a)

        # Slack in (10), multiplied by 2 P^2. Its grouped terms are
        # nonnegative under the monotonicity hypotheses.
        slack = (2*(P*au+cov(U, 1)) +
                 2*(P*(at+ax)+cov(T, 2)+cov(X, 2)) +
                 2*(P*at-cov(T, 2)) +
                 P*phi(F5, 0)+2*(delta2-4*k)*x)
        lhs = 2*P*(v+4*w+6*y+R2+k*s)+4*k*x
        rhs = 2*P*(2*t+d2-b2-b3-b4)+(cost[0]+2*k)*f5
        check(lhs+slack == rhs, (r, key, "10"))
        check(2*a+p2-2*ell*P+2*v == 4*g+2*h+2*z+2*(f2+f3-f4)-f5, (r, key, "12"))
        common = v-2*t-2*y-3*h+f4-3*f2
        plus = 2*(common+4*w-6*x+3*z+3*f3)-3*f5
        minus = 2*(common-2*w-3*z-6*g-3*f3)+3*f5
        check(2*ell*P+3*p2-6*a == plus and 2*ell*P-3*p2-6*a == minus, (r, key, "13"))
        check(3*a+d2 == 3*n*P-gamma*(P+r-1), (r, key, "constant"))
    return len(tests), 2*(r+1)


if __name__ == "__main__":
    rows = [verify(r) for r in range(1, 41)]
    print("PD10, r=1..40: formal coordinates", sum(a for a, _ in rows),
          "and covariance checks", sum(b for _, b in rows))
