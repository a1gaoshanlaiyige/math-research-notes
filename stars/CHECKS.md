# Checking the odd-star perimeter estimates

Run `python3 check_stars.py` with Python 3.9 or later. The script needs only the standard library. To typeset the manuscript, run `pdflatex stars.tex` twice.

* For every odd order from 3 to 501 the script evaluates the Fourier multiplier at positive frequencies from 2 through 24 times the order. It checks the minimizing frequency, its value and the ratio of the upper and lower geometric bounds.
* At each odd order from 3 to 25 it tests four phases of the support perturbation in Section 3. The linearized stationary direction determines the perturbed normals. The script constructs the actual boundary contacts, checks their cyclic ranks and sums Euclidean chord lengths. Centered differences at two step sizes with Richardson extrapolation estimate the quadratic coefficient in equation (4). The allowed relative error is 0.000002.

The recorded run passed all 250 multiplier scans and all 48 chord tests. The largest relative error in the quadratic coefficient was approximately 2.5e-7. Floating-point output may vary slightly by platform.

These are finite numerical consistency checks. They do not certify a global maximizer, prove the nonsmooth inequality, or establish priority. The analytical arguments are in the manuscript.
