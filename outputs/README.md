# Saved outputs and the commands behind them

All commands are run from inside `code/`. In each file a line that starts with `$` is the command, and the
lines below it are what the command printed. The calibration is `β = 0.99`, `θ = 0.75`, `η = 6`, debt of
market value 60 in units of the tax cap; `Π̄ = 1.0592` and `a = 0.1747`. In the outputs `d` is the fraction of
the target path to which the price level has fallen, `omega` the decay rate of the coupon of long debt
(`omega = 0` is one-period debt), `K` the length of a zero-rate episode, `n` the length of a hike phase before
it, `M`, `R`, `boom` or `minboom` the required range (or peak) of marginal utility, `sigma2_...` the same number
for CRRA utility with curvature 2, and `err` the residual of the fixed point.

| Output file | Program and arguments | What it gives |
|---|---|---|
| `minboom.txt` | `minboom.py` | Theorem 4 and Table 1: the peg's bill at eight deflation depths, with local exponents next to `1/(1-a) = 1.2116`. |
| `cbbound.txt` | `cbbound.py` | Theorem 5: the lower bound for every strategy next to the peg's bill; local exponents next to `1+a = 1.1747`. |
| `zlbscan.txt` | `zlbscan.py 0.1 0.01 0.001 0.0001` | Theorem 6 and Table 2: the best zero-rate episode at four depths (`K`, bill, ratio to the bound, ratio of the peg to the episode). |
| `zlbpolicy.txt` | `zlbpolicy.py` | The same comparison from a second program with a different search over `K`. See the note below. |
| `lamZ.txt` | `lamZ.py` | The period-`T` price is non-increasing in the anchor, and strictly decreasing where the rate is not at zero (used in Proposition 2). |
| `ratehike.txt` | `ratehike.py` | Table 3: the on-path response to a permanent rise in the peg, for four maturities. |
| `hikeboom.txt` | `hikeboom.py` | Proposition 6: the bill of a bank that holds a higher peg off the path, with the exponent `1/(1-a(Π'))`. |
| `hikefront.txt` | `hikefront.py 0.01 Π'`, two values of `Π'` | Proposition 7: the best zero-rate episode when the on-path peg is higher. |
| `longdebt.txt` | `longdebt.py 0.01 0.001` | Long debt: zero-rate episodes without a hike phase, next to a first lower bound. See the note below. |
| `ldfront.txt`, `ldfront_a.txt` to `ldfront_h.txt` | `ldfront.py d omega K-list delta-list` | Long debt: the bill of an episode of length `K` that cuts to zero at once (the column "Episode" of Table 4). `K = 0` is the peg. |
| `ldbound2.txt` | `ldbound2.py 0.01` | The bound `R_LP` of Proposition 8 from a first program. See the note below. Searches integer switch dates only. The exact linear program differs only at omega = 0.99, d = 0.001, where a path whose first increase is partial gives 625.6 instead of 625.7. |
| `ldbound3.txt` | `ldbound3.py omega d-list`, four values of `omega` | The bound `R_LP` of Proposition 8 (the numbers in Table 4). Searches integer switch dates only. The exact linear program differs only at omega = 0.99: 625.607 instead of 625.661 at d = 0.001, and 146530.25 instead of 146530.49 at d = 1e-5. No entry of Table 4 changes. |
| `ldhike_a.txt` to `ldhike_k.txt` | `ldhike.py d omega n-list rate-list K-list` | Theorem 8 and Table 4: hike paths `H(n,K)`, a hike of `n` periods followed by a zero-rate episode of length `K`. |
| `ldsig.txt`, `sigsearch_a.txt` to `sigsearch_c.txt` | `ldsig.py d omega sigma n K`, `sigsearch.py d omega sigma n K` | Proposition 10 and Table 5: CRRA utility; the bill at four curvatures, and a local search over `(n, K)`. |
| `lcurv.txt`, `lcscan_a.txt` to `lcscan_e.txt` | `lcurv.py`, `lcscan.py d omega sigma phi n-list K-list` | Convex labor cost, Table 6: range, boom, slump and peak dispersion (`maxDelta`). Only solves with `err` below tolerance are reported in the paper. |
| `welfare_a.txt` to `welfare_c.txt` | `welfare.py d omega phi n:K ...` | Table 7: discounted utility loss, peak dispersion and peak hours of each continuation. |

Notes.

- `hikeboom.py`: in this version the printed exponent is the paper's `a(Π') = ln(1/β) / ln(Π̄/Π')`. An earlier
  copy of the program printed a different expression in that column; the computed bills and local exponents
  are unchanged.
- `zlbpolicy.py`, `longdebt.py` and `ldbound2.py` are slow (about one to three hours each). `longdebt.txt` and
  `ldbound2.txt` are complete. `zlbpolicy.txt` is complete as well: its last depth (`d = 0.0001`) finished
  after version 1.1 was released and was added then. All four depths agree with `zlbscan.txt`.
- In `longdebt.txt` the episode length is searched in a window around the one-period rule. At `omega = 0.99`
  the printed value is at the edge of that window and is not a minimum (`ldfront_e.txt`, `ldfront_h.txt`: the
  range rises with `K` from the peg's value); the paper gives no entry there.
- Running times on a desktop computer range from under a minute (`minboom.py`, `cbbound.py`, `lcurv.py`) to
  about half an hour (`zlbscan.py`) and longer for the three programs above.
