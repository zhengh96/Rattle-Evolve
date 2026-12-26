# When a rounded reference is misleading

An agent noticed a discrepancy while reviewing a numerical enclosure. A displayed reference fell slightly below a computed lower bound. An independent reviewer suggested checking the sign before squaring. This release extracts that idea into a separate, reusable check. The example below was constructed for public testing.

## One false agreement and one false disagreement

Take x = √(2 + √2). Let q = 4160783518353059 / 2251799813685248. In a binary64 calculation of x the result may be q. The singleton [q, q] therefore passes a comparison against that rounded result. It fails against the real x.

A tighter test gives the reverse error. The interval [q + 2⁻⁶⁰, q + 2⁻⁵²] contains x and excludes q. Widening the interval by a floating-point tolerance would hide both issues.

## Exact comparison

All inputs to `contains_root` are integers or fractions. Check that d and a + b√d are nonnegative. The sign of u + v√d is immediate when the terms have the same sign. When they oppose, compare u² to v²d and retain the direction given by their signs. Reject negative upper endpoints. Nonpositive lower endpoints are automatic. For positive endpoints, apply the sign test to the difference between the radicand and the squared endpoint, reversing the inequality at the upper end.

A review supplied the nonnegative-coefficient check. This implementation also handles signed coefficients, sign changes at zero and severe cancellation. Independent tests use exact squares and enclosing the inner radical by integer square roots. There are no changes to the previous distance refinement rule.

The result certifies inclusion of one exact algebraic value. A wrong model, incorrectly transcribed coefficient or uncertain measurement can still make the comparison irrelevant. The review led to a useful implementation change. This is not a controlled evaluation of whether the agent improves over time.

To revert, use the previous release commit `290949c` in a separate checkout and remove callers of the new interface.
