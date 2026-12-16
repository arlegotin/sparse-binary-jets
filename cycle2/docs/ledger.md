# Cycle 2 claim ledger • opened 16 December 2026

Baseline HEAD 66d2775dbe05fe3f7dd750790b159a336f8a7ef7 on clean main.
Cycle-1 manifest SHA-256
641edf07ceecbafd274b43673ab1900927c4c60de07f7ba17aa1c2a036f8989f.
Use cycle2/ only, with regenerable data under .runs/cycle2/. No
publication, tag or remote changes. All claims below entered as
**proposals from the cycle-2 brief**. Priority is unresolved.

|Claim|Dependencies|Opening status|
|---|---|---|
|C2.1 joint progression|D1, F6–F7, pairwise collision test|599983 arithmetic reproduced, progression under review|
|C2.2 eligible classes and 80 patterns|C2.1 map, CRT, reciprocity, fixed PNT in AP|pending|
|C2.3 density one, bit solver|C2.2, elementary template sieve, Mertens|pending|
|C2.4 degree saving|C2.3 families, separate mean-square argument, Bombieri–Vinogradov|pending|
|C2.5 fixed nonsquares|F8, anisotropy, fixed PNT in AP|pending|

The baseline reference script, standalone verifier, all 27 unit tests,
six mutations and five-pattern probe passed. Both 599983 targets cost
24 under the old dispatcher and eight via the supplied factors.
Before tuning, freeze primes in (2,100000] and (100000,500000], plus
every 100th prime in (1000000,10000000], counting from one. Hash the
compact decimal JSON array followed by one LF. No handpicked witnesses
enter these panels. Compare python3 -m cycle2.panels with results/panels.json
inside cycle2/. Joint success always joins on the same input prime.
