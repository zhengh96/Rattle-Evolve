# Absolute relative error on a finite support

Use this reference to check small problems with known targets or to audit an approximate scorer. Feed it aligned integer masses for the target and proposal. Divide each vector by its own sum to obtain p and q. Proposal masses must all be positive. Conversion from measured floating-point probabilities to integers can change the problem. Bounds apply only to the supplied masses.

For n iid draws under q let W = p/q and S = mean(W). Then E[S] = 1. For ordinary importance sampling with unnormalized target Zp, S equals the estimate divided by Z. Equal expected positive and negative deviations give

    E|S - 1| = 2 E[max(0, 1 - S)].

Round each W up or down to multiples of 1/m. The deficit decreases with W and is 1-Lipschitz in S. Rounding in both directions brackets the answer with total width at most 2/m. In each calculation, form a polynomial with the unnormalized proposal counts at the rounded integer indices. The nth power counts all ordered draws by total index. Terms of degree nm or higher contribute zero and can be discarded throughout, since indices are nonnegative. This truncation uses the deficit identity and preserves the effect of rare large weights on the original loss.

The code packs coefficients as integer digits, using a radix larger than the total number of paths. Products through degree n in the input polynomial therefore have no digit carries. A low-bit mask drops high coefficients. Decoding and dividing by the total path count gives exact rational endpoints. The implementation limits draws to 64, nm to 262144, and nm times n times the bit length of the proposal mass sum to 16 million. Scale out shared factors or reduce m if rejected.

## A reproducible reversal

For target (4,96), proposals (1,99) and (9,91) give one-draw variances 9/99 and 25/819 respectively. The second has lower variance and lower expected squared error for any fixed sample size. Yet enumerating the 16 ordered samples at four draws gives absolute relative errors in expectation of 0.05821794 and 0.07535710 respectively. The first wins for that decision. Neither ranking addresses error after taking a logarithm. See the independent enumeration in [the tests](../tests/test_risk.py).

The bounds assume iid sampling with replacement and exact probabilities. Correlated draws, self-normalized ratios and unseen physical states need different models. This is an offline reference that requires information normally unavailable during sampling. The example establishes no advantage for a particular agent or application.

## Reuse and return

Run `python3.12 -B -m unittest discover -s tests` from the checkout. If intervals overlap, increase the grid within the documented limits or report an unresolved comparison. Preserve the exact input masses and return a synthetic failing example, runtime, revision and an independent enumeration with improvements. For rollback remove the isolated environment or reinstall the previously pinned revision.
