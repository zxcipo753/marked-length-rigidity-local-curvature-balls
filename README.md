# Marked length spectrum rigidity under a curvature condition on balls

**Peiwei Wu and Qian Peng** · December 26, 2026  
Correspondence to [Qian Peng](mailto:zxcipo753@gmail.com)

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py) · [Citation](CITATION.cff)

## Main result

Let $M_1$ and $M_2$ be smooth closed connected Riemannian manifolds of the same dimension $n \ge 3$. Assume that the geodesic flow of $M_1$ is Anosov. For each $y \in M_2$, choose a number $a_y > 0$ for which

$$
a_y^2 \le -\sec_2 \le \tfrac{3}{2}a_y^2
\qquad\text{on the entire closed ball }\overline{B}_{M_2}(y,10/a_y).
$$

If a fundamental group isomorphism preserves the length of every nontrivial conjugacy class, an isometry realizes that marking up to inner automorphism. Under the same geometric assumptions every time-preserving topological conjugacy is the differential of an isometry followed by a constant time translation.

The condition is imposed only on the target. A single scale gives the curvature interval $[-3/2,-1]$ after rescaling. Allowing the scale to vary gives targets with **any prescribed global ratio** $\max(-\sec_2)/\min(-\sec_2)>1$ in every dimension considered. Section 8 constructs such examples. Even at ratio four, the condition still controls all planes at all points of each ball. The theorem leaves the general higher-dimensional Burns–Katok conjecture and the full quarter-pinched class open.

## Proof and scope

The proof first normalizes a time conjugacy by velocity reversal. Its restriction to a sphere of directions has footpoint derivative $B$ and covariant angular derivative $C$. For $T=BC^{-1}$ and the target Jacobi operator $R_w$, put $K=\operatorname{tr}(T^*(-R_w)T)$. The proof compares two averages of $\log|\det C|$.

| Where to look | Estimate |
| --- | --- |
| Sections 1–2 | A one-sided regularity argument gives a strict contact $C^1$ conjugacy. The integrated orbit identity gives a lower bound with coefficient $1/2$ on the mean of $K$. |
| Sections 3–7 | An endpoint estimate localizes a whole projected sphere. Radial comparison and Gaussian transport give an upper bound with coefficient $49/100$ on each sphere. Integrating forces $B=0$. |
| Section 9 | A varying curvature profile gives a positive mean of $\log\lvert\det C\rvert-K/2$ on isolated Legendrian spheres. These examples do not give a conjugacy or a counterexample to rigidity. |
| Section 10 | The extension to Anosov sources uses positivity of the sum of the two transverse horosphere forms. |

Our [smooth-conjugacy preprint](https://doi.org/10.5281/zenodo.25645687) gives the orbit energy identity and the unweighted $4/315$ example. The new obstruction in Section 9 persists after subtracting half the curvature energy.

[Contemporaneous independent work by Ian D’Ambrosio](https://doi.org/10.5281/zenodo.25645602) treats negatively curved pairs in dimension three. Our independent proof gives the one-sided result in every dimension $n \ge 4$, treats dimension three under the same ball condition and permits a general Anosov source throughout.

## Reproduce the calculations

From the repository root, run

```sh
python3 -I -B -W error verify.py
```

The script requires Python 3.8 or later and uses only the standard library. It bounds all 1,317 closed cells covering $[0,\operatorname{arcosh}2]$ in (22) by rational arithmetic with series remainders. It checks the moment and transport constants, the coefficient $3505530569681/7168720000000<49/100$ in (23), and the two polynomial evaluations for the obstruction. The quadratic coefficient in (27) vanishes at $a_*=1989/28$ and equals $4016/23205$ at $a_*=80$.

The symplectic, paired-shift and Lorentzian calculations check individual examples. The geometric and analytic arguments, including convergence, the all-order moment estimate and the asymptotic remainders, are in the paper.

To rebuild the PDF with [Tectonic](https://tectonic-typesetting.github.io/), run

```sh
tectonic main.tex
```

## Citation and license

Peiwei Wu and Qian Peng, *Marked length spectrum rigidity under a curvature condition on balls*, preprint (2026). [Repository](https://github.com/zxcipo753/marked-length-rigidity-local-curvature-balls).

The manuscript and companion calculations are distributed under [CC BY 4.0](LICENSE).
