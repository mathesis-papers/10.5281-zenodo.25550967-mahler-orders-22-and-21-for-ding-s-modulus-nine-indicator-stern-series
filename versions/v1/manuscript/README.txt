Mahler orders 22 and 21 for Ding's modulus-nine indicator Stern series

Haobo Ma and Wenlin Zhang, 2026. CC BY 4.0.

Build note.tex with Tectonic 0.17.0 using tectonic note.tex, or run
pdflatex note.tex twice. The bibliography is included in note.tex.
Use Python 3.8 or later with the standard library to run python3 check.py.

Theorem 1 gives the least homogeneous order over Q[x] and Q(x).
The linked Lean theorem ding_q5_a_nine proves this result and the
signed-minor identity. Corollaries 2 and 3 have written proofs.

The program compares the digit states and shifts with the scalar
recurrence through index 4095 and checks all transition degree bounds.
It reproduces the six residues in Sections 3 and 4 in this order
    det H, det N(0), det O_21(2), t_21, det N(t_21), p_22(2)
    62, 1, 15, 97, 51, 58  (modulo 101).
It evaluates all 276 maximal minors of the augmented matrix in Section 5
at x = 6. Their product is 34 modulo 101. For the active matrix in
Section 6 the minimum entry of B^6 is 1 and its extreme column sums
are 243 and 701. The degree descent and the growth argument in the
text explain how these finite calculations enter the proofs.
