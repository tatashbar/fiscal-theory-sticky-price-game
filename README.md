# Selecting the Fiscal Theory in a Sticky-Price Game: Re-Anchoring, Off-Path Booms and the Price of Nominal Debt

Tohid Atashbar. Version v1.2, 19 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.24960508 (all versions). Version 1.2: https://doi.org/10.5281/zenodo.25437328 . Version 1.1: https://doi.org/10.5281/zenodo.24962064 . Version 1.0: https://doi.org/10.5281/zenodo.24960509 .

## What this is

A paper (`paper/ftpl_sticky_game.pdf`, 29 pages, with its LaTeX source), the programs behind its numbers
(`code/`) and their saved outputs (`outputs/`).

The companion paper "An Invariant Price Range for the Nonlinear Calvo Model",
https://github.com/tatashbar/nonlinear-calvo-invariant-price-range (Zenodo: https://doi.org/10.5281/zenodo.24960276),
gives the results on the Calvo block that the selection theorem uses under convex labor cost.

## The question

The fiscal theory of the price level says that the price level adjusts so that the real value of nominal
government debt equals the present value of surpluses. Bassetto (2002) showed, in an endowment economy with
flexible prices, that a government that is a player can deliver that price level as the unique outcome of a
game. Angeletos, Lian, Wolf and Zhang (2026) note that it is an open question whether this carries over to the
New Keynesian model. Can a government with capped taxes and no default do it when prices are sticky, and
what does it cost?

## What is in the paper

The setting is the nonlinear Calvo model under an interest-rate peg. Resetting firms move before the
government, as in Atkeson, Chari and Kehoe (2010), and a strategy must leave an equilibrium continuation after
every history, including deflations of any depth caused by resetting firms. `Π̄ = θ^(-1/(η-1))` is the fastest
pace at which Calvo prices can rise, and `a = ln(1/β)/ln Π̄`.

- Two limits. If `β Π̄ < 1`, no strategy that holds the peg leaves an equilibrium after every history
  (Theorem 1). If continuations are uniformly bounded, no strategy does (Lemma 7), and with a bound imposed
  from outside fiscal policy selects nothing (Theorem 2, known in substance).
- Selection. If `β Π̄ ≥ 1`, a re-anchoring strategy, which stops taxing after a departure and re-anchors the
  nominal path upward after a deep deflation, has an equilibrium after every history and a unique equilibrium
  outcome: the fiscal-theory price level for the government's own on-path surplus (Theorem 3, Corollary 1).
  Taxing more after a departure fails (Proposition 1).
- The price of the off-path continuations. After a deflation to a fraction `d` of the target path, every
  strategy with capped taxes and a zero lower bound needs a range of marginal utility of order `d^(-(1+a))`
  (Theorem 5). A zero-rate episode attains the exponent (Theorem 6) and, in the computations, comes within
  0.8 percent of the bound. Holding the peg costs `d^(-1/(1-a))` (Theorem 4). A strategy that pairs the fiscal
  anchor with a zero-rate episode after the first departure selects at a cost within a constant factor of the
  bound (Propositions 2 and 3). A strategic central bank can select on its own, but the bill then falls on
  off-path taxes (Proposition 4).
- Rate hikes. With one-period debt the game selects the Fisherian response to a permanent hike
  (Proposition 5). A bank that holds a higher peg off the path pays more, and above a threshold no peg strategy
  exists (Propositions 6 and 7).
- Long-term debt. The exponent is the same (Theorem 7). A sustained hike at the pace of the fastest reflation,
  followed by a zero-rate episode, is the cheapest continuation found in the marginal-utility measure
  (Theorem 8, Propositions 8 and 9), and its length has a closed form (Corollary 3). By discounted utility
  the ranking reverses: cutting to zero is cheaper.
- Robustness. Measured in marginal utility the bill does not depend on utility curvature (Proposition 10).
  With convex labor cost the selection theorem holds for log utility and a Frisch elasticity of at least one
  (Remark 1, through the companion paper), and the bill is studied numerically.

At the calibration (`β = 0.99`, `θ = 0.75`, `η = 6`, debt 60 in units of the tax cap) a 99 percent deflation
needs a consumption range of about 100 to 1 under log utility.

## What is known and is used as such

- The idea that government strategies deliver the fiscal theory is Bassetto's (2002, 2005). The timing and the
  requirement of an equilibrium after every history follow Atkeson, Chari and Kehoe (2010), who obtain unique
  implementation in a Calvo economy through monetary policy with fiscal policy Ricardian by assumption.
- The critique that the valuation equation alone does not select: Kocherlakota and Phelan (1999), Buiter (2002),
  Niepelt (2004). Theorem 2 restates it; Angeletos, Lian, Wolf and Zhang (2026) reach the corresponding
  conclusion in a New Keynesian model in which households are the only players.
- The on-path responses to rate hikes with short and long debt are the known fiscal-theory responses
  (Sims 2011, Cochrane 2023).
- No earlier statement of the selection theorem for Calvo pricing, of its boundary for peg strategies, or of
  the bound on the off-path continuations was found.

## Limits

- The main results are for linear disutility of labor. With convex labor cost only the selection theorem is
  extended; the off-path bill is numerical there, and in some cases the iteration did not converge.
- Taxes are lump-sum and capped, there are no transfers and no default, and prices are not indexed.
  Deviations are aggregate: resetting firms post a common price.
- The impossibility for `β Π̄ < 1` covers strategies that hold the peg at every node. Whether a strategy that
  lowers the rate off the path can select there is not studied.
- The selection runs on off-path continuations with very large booms. A reader who rejects such continuations
  is left with Theorem 2.
- Proposition 9 (long debt and the one-period bound): part (i), that in the limit of deep deflations the
  lower bound with long debt lies between 0.9998 times and one times the one-period bound at the effective
  debt (the upper side holds at every depth), is proved given one computed input; parts (ii) to (iv) are a
  proof sketch that rests on two computed inputs. The factor 0.8 percent, every table, the results under convex labor cost and the utility losses are
  computed, not proved. Conjecture 1 is open.
- The numbers use one quarterly calibration. Which continuation minimizes the utility loss with long debt is
  open.

## Changes in version 1.2

At the request of the moderators of Hexagon, Proposition 9(i) was revised. Version 1.1 stated that the
linear-programming lower bound for long debt equals, in the limit of deep deflations, the one-period bound at
the effective debt B*. Its proof covered only paths whose first increase is a full step; a path with a partial
first increase, which Proposition 8 admits, lowers the bound in the limit by about 0.013 percent at omega = 0.99 and 0.0017 percent at omega = 0.95.
Part (i) now proves a two-sided bound: the long-debt bound is at most the one-period bound at B*, and in the
limit of deep deflations at least 0.9998 times it. The band in part (iii) widens from [1.0083, 1.0084] to
[1.0083, 1.0086], and part (iv) gives its factor as between 0.9997 and 1.0001. The abstract, the introduction
and the last section were changed to match. No table and no other number changes.

## Changes in version 1.1

One row of Table 6 (convex labor cost, one-period debt, episodes of length 50, 65 and 76) gave a single peak
boom and a single deepest slump for the three lengths. It now gives the three values of each, as in
`outputs/lcscan_c.txt`. The last section of the paper states which corrections the second runs of the programs
led to. No theorem and no other number changes.

## How to check

Python 3 with `numpy`. Run the programs from inside `code/`.
`outputs/README.md` lists the command and the output file behind each number. To rebuild the paper:
`pdflatex ftpl_sticky_game.tex`, three times, in `paper/`; the reference list is written out in the source,
so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Claude Fable 5.2
(Anthropic) and Astra 6.2 (OpenAI), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
see the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to separate AI-assisted checks of the arguments, with corrections where needed. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Selecting the Fiscal Theory in a Sticky-Price Game: Re-Anchoring, Off-Path Booms and the Price of Nominal Debt.* Version 1.2, 19 December 2026. https://doi.org/10.5281/zenodo.24960508 (all versions); https://github.com/tatashbar/fiscal-theory-sticky-price-game.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
