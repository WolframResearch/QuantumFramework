BeginTestSection["SICPOVM - exact fiducial certificates"]

(* Over K = Q(Sqrt[15]) the old quartic base generator h has degree
   two. Reduce each coefficient to a+b h. With h' the other root,
   F = R(h) R(h') and U = T(h) R(h') + T(h') R(h). Check every
   coefficient of F and U against the direct two-class search. *)
VerificationTest[
    Module[{base, r, t, u, factors, direct, conv, matches},
        {base, r, t} = Wolfram`QuantumFramework`PackageScope`starkSICCertificate[9];
        direct = Wolfram`QuantumFramework`PackageScope`quadraticSICCertificate[9, 210];
        factors = Rest[FactorList[base . u^Range[0, Length[base] - 1], Extension -> Sqrt[15]]][[All, 1]];
        conv[v_, w_] := Expand[ListConvolve[v, w, {1, -1}, 0]];
        matches[q_] := Module[{m, tr, det, basis, a, b, norm, numerator},
            m = Expand[q/Coefficient[q, u, 2]];
            tr = -Coefficient[m, u, 1];
            det = m /. u -> 0;
            basis = {{1, 0}, {0, 1}, {-det, tr}, {-det tr, tr^2 - det}};
            {a, b} = Transpose[Expand[r . basis]];
            norm = Expand[conv[a, a] + tr conv[a, b] + det conv[b, b]];
            numerator[mat_] := With[{ce = Transpose[Expand[mat . basis]]}, {c = First[ce], e = Last[ce]},
                Expand[2 conv[a, c] + tr (conv[a, e] + conv[b, c]) + 2 det conv[b, e]]
            ];
            Expand[direct[[2]] . {1, Sqrt[15]}] === norm &&
                Expand[direct[[3]] . {1, Sqrt[15]}] === (numerator /@ t)
        ];
        First[direct] === {-15, 0, 1} && Dimensions[direct[[3]]] === {32, 18, 2} &&
            AnyTrue[factors, matches] &&
            AssociationQ[Wolfram`QuantumFramework`PackageScope`verifyStarkSICCertificate[9, direct]]
    ],
    True,
    TestID -> "SICPOVM-direct-quadratic-norm-and-interpolation"
]

VerificationTest[
    With[{data = Wolfram`QuantumFramework`PackageScope`quadraticSICCertificate[4, 160]},
        {result = Wolfram`QuantumFramework`PackageScope`verifyStarkSICCertificate[4, data]},
        {First[data], Length[data[[2]]] - 1, result["Branches"]}
    ],
    {{-5, 0, 1}, 2, 4},
    TestID -> "SICPOVM-quadratic-duplicate-rows"
]

(* Check the split-prime certificate independently of the direct
   quotient-ring verifier used for the fully expanded measurement. *)
VerificationTest[
    Module[{data, verified, p, expected},
        data = Wolfram`QuantumFramework`PackageScope`starkSICCertificate[8, 180];
        verified = Wolfram`QuantumFramework`PackageScope`verifyStarkSICCertificate[8, data];
        p = verified["ProjectorPreview"];
        expected = 8 First[QuantumMeasurementOperator["SICPOVM"[8, Method -> "Stark",
            WorkingPrecision -> 180]]["POVMElements"]];
        verified["Branches"] == (Length[data[[1]]] - 1) (Length[data[[2]]] - 1) &&
            Max[Abs[p - N[expected, 50]]] < 10^-38
    ],
    True,
    TestID -> "SICPOVM-split-prime-even"
]

VerificationTest[
    Module[{data = Wolfram`QuantumFramework`PackageScope`starkSICCertificate[7, 180]},
        data[[3, 1, 1, 1]] += 1;
        Wolfram`QuantumFramework`PackageScope`verifyStarkSICCertificate[7, data]
    ],
    Failure["SICConstruction", KeyValuePattern["Stage" -> "Norm"]],
    SameTest -> MatchQ,
    TestID -> "SICPOVM-reject-corrupt-overlap"
]

(* Fourier inversion along each cyclic diagonal of a WH fiducial projector
   turns the squared displacement overlaps into cyclic autocorrelations.
   They should be (delta[a,0] + delta[b,0])/(d+1). This avoids adjoining
   roots of unity of order d to the field of the fiducial. *)
sicCorrelationsQ[d_] := Module[{p, diagonals, residuals},
    p = d Normal[First[QuantumMeasurementOperator["SICPOVM"[d]]["POVMElements"]]];
    diagonals = Table[Diagonal[RotateRight[p, {a, 0}]], {a, 0, d - 1}];
    residuals = Table[
        With[{row = diagonals[[a + 1]]},
            Expand[row . Conjugate[RotateRight[row, b]] - (Boole[a == 0] + Boole[b == 0]) / (d + 1)]
        ],
        {a, 0, d - 1}, {b, 0, d - 1}
    ];
    AllTrue[RootReduce[Flatten[residuals]], # === 0 &]
]

VerificationTest[
    Select[{2, 3, 4, 7, 19}, ! sicCorrelationsQ[#] &],
    {},
    TestID -> "SICPOVM-exact-cyclic-correlations"
]

VerificationTest[
    With[{p = 8 QuantumMeasurementOperator["SICPOVM"[8]]["POVMElements"]},
        {rows = Flatten /@ p},
        Total[p] == 8 IdentityMatrix[8] && rows . ConjugateTranspose[rows] == (1 + 8 IdentityMatrix[64])/9
    ],
    True,
    TestID -> "SICPOVM-exact-Hoggar-Gram"
]

(* In the qubit Schmidt basis every nonidentity Pauli has diagonal
   (1,-1)/Sqrt[3] and off-diagonal Sqrt[2/3] times a cube root of unity.
   Without a qutrit shift the overlaps are Fourier coefficients of (p,x,y)
   or (p,-x,-y)/Sqrt[3]. With a shift, the identity Pauli gives modulus
   Sqrt[x y]. For the other Paulis the three terms have squared norms
   2 p x/3, x y/3, 2 p y/3. Their cyclic autocorrelation vanishes iff
   Sqrt[x] Exp[3 I alpha] + Sqrt[y] Exp[3 I beta] = Sqrt[2 p].
   Verify real and imaginary parts before taking cube roots. *)
VerificationTest[
    Module[{p, x, y, a, b, c, s, u, basis, paulis},
        p = (1 - Sqrt[3/7])/2;
        x = (1 - p + Sqrt[(1 - p)^2 - 4/7])/2;
        y = 1 - p - x;
        a = (2 p + x - y)/(2 Sqrt[2 p x]);
        b = (2 p + y - x)/(2 Sqrt[2 p y]);
        c = Sqrt[(1 + 1/Sqrt[3])/2];
        s = Sqrt[1 - c^2];
        u = (1 + I)/Sqrt[2];
        basis = {{c, u s}, {s, -u c}};
        paulis = Table[Conjugate[basis] . PauliMatrix[j] . Transpose[basis], {j, 3}];
        0 < a^2 < 1 && 0 < b^2 < 1 && AllTrue[RootReduce[Flatten[{
            p + x + y - 1, p (1 - p) - 1/7, x y - 1/7,
            x (1 - a^2) - y (1 - b^2), Sqrt[x] a + Sqrt[y] b - Sqrt[2 p],
            (1 - 2 p)^2/3 - 1/7, 1 - 3 (p (1 - p) + x y) - 1/7,
            (p^2 + x^2 + y^2 + p (x + y) - x y)/3 - 1/7,
            (2 p (x + y) + x y)/3 - 1/7, Conjugate[basis] . Transpose[basis] - IdentityMatrix[2],
            Table[{op[[1, 1]] - 1/Sqrt[3], op[[2, 2]] + 1/Sqrt[3], op[[1, 2]]^3 - (2/3)^(3/2)}, {op, paulis}]
        }]], # === 0 &]
    ],
    True,
    TestID -> "SICPOVM-qubit-qutrit-phase-identities"
]

(* d = 5, arXiv:2612.04533 section 4. Reconstruct the Weyl coefficients
   with rational interval endpoints. Only the square roots need enclosing.
   The four z solve z^2 - t z + 6 = 0, so conjugate pairs have product 6.
   The label cycle makes negation conjugate them. Thus P is Hermitian of
   trace one and has the prescribed overlaps once P^2 = P is established.

   Why a finite check proves equality: t solves a monic quadratic with
   integral coefficients over Q(Sqrt[3],Sqrt[5]) (use (1+Sqrt[5])/2).
   Adjoining two discriminant roots, four z and a fifth root of unity
   takes at most seven quadratic extensions, so the degree is <= 512.
   Every conjugate has |sum| < 12, |product| < 43, |t| < 16, |z| < 32.
   B = 30 P has algebraic integer entries of modulus < 160 at every
   embedding. Each entry of B.B - 30 B is bounded by 10^6 there. A nonzero
   entry has absolute field norm >= 1, so its modulus here is >= 10^-3066.
   Check both components against half that lower bound. *)
VerificationTest[
    Module[{scale = 2^11200, lower, rt, r, f, pairs, conj, mul, z, labels, co, w, ws, mat, re, im, residuals},
        lower[n_] := Floor[Sqrt[Floor[n scale^2]]];
        rt[v_] := Interval[{lower[Min[v]], lower[Max[v]] + 1}]/scale;
        r = rt[3];
        f = rt[5];
        pairs = Table[
            With[{sum = (3 - 5 r + sign f (3 - r))/2, product = -6 + sign 6 f (1 - r)},
                Table[With[{t = (sum + e rt[sum^2 - 4 product])/2},
                    {t/2, rt[24 - t^2]/2}], {e, {-1, 1}}]
            ],
            {sign, {-1, 1}}
        ];
        conj[{a_, b_}] := {a, -b};
        mul[{a_, b_}, {c_, d_}] := {a c - b d, a d + b c};
        z = {pairs[[1, 1]], pairs[[2, 2]], pairs[[1, 2]], conj[pairs[[2, 1]]]};
        labels = NestList[Mod[{{2, 4}, {3, 2}} . #, 5] &, {0, 1}, 23];
        co = ReplacePart[ConstantArray[{0, 0}, {5, 5}], Join[{{1, 1} -> {6, 0}},
            Thread[(labels + 1) -> Catenate[ConstantArray[Join[z, conj /@ z], 3]]]]];
        w = {(f - 1)/4, rt[10 + 2 f]/4};
        ws = {{1, 0}, w, mul[w, w], conj[mul[w, w]], conj[w]};
        mat = Table[With[{k = Mod[i - j, 5]},
            Total[Table[mul[co[[k + 1, l + 1]], ws[[1 + Mod[(3 k + j) l, 5]]]], {l, 0, 4}]]
        ], {i, 0, 4}, {j, 0, 4}];
        re = mat[[All, All, 1]];
        im = mat[[All, All, 2]];
        residuals = Flatten[{re . re - im . im - 30 re, re . im + im . re - 30 im}];
        DuplicateFreeQ[labels] && Drop[labels, 12] == Mod[-Take[labels, 12], 5] &&
            AllTrue[residuals, Max[Abs[#]] < 10^-3066/2 &]
    ],
    True,
    TestID -> "SICPOVM-quintic-dimension-integral-norm-certificate"
]

EndTestSection[]
