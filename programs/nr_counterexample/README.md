# Exact third-prime counterexample replay

Run with Node.js 18+ and no external packages: `node check.cjs > actual.json` then `cmp actual.json ../../outputs/nr_counterexample.json`.

For S={2,11777}, radius 1/32, r=23, the strict modulus test is `32*min(x mod d,d-(x mod d)) < d`. Checking all residues modulo 512 against moduli 2, 16, 512 leaves only zero, so all witnesses are multiples of 512. The program checks each multiplier 1 through 64129. For either prime p, moduli p^(n^2)>32*512*64129 automatically pass, because every x in the search range has x/d<1/32. Hence there is no untested tail. The exact six multipliers are 253, 897, 1150, 1794, 2047, 64129; the first not divisible by 23 gives 32834048. The finite count at c=0,1,2 is 1,2,2 and the counting height is 524288. No general minimum bound or completeness of any other enumeration is asserted.
