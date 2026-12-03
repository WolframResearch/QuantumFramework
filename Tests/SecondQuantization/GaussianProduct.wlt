Needs["Wolfram`QuantumFramework`"]
Needs["Wolfram`QuantumFramework`SecondQuantization`"]

(* A product of Gaussian exponentials of coupled modes is ordered as matrix data: the matrices of the factors multiply,
   the shifts move through, and the root of Det[D] is continued along each factor in turn.  References are Fock matrix
   elements of the product of MatrixExp on 60 levels per mode, which change by less than 10^-11 at 48 levels. *)

$ladderHamiltonian[h_, lin_] := Module[{n = Length[h]/2, v, xi},
    v = FieldVariables[Range[n]];
    xi = Join[(v[[1]] + v[[2]])/Sqrt[2], I (v[[1]] - v[[2]])/Sqrt[2]];
    BosonicNormalOrder[Total[Flatten[Table[h[[i, j]]/2 xi[[i]] ** xi[[j]], {i, 2 n}, {j, 2 n}]]] + lin . xi, v]
]

$v = FieldVariables[{1, 2}];

(* factors {{h, lin, t}, ...} give e^(-I t1 H1) e^(-I t2 H2) ... *)
$product[fs_] := NonCommutativeMultiply @@ (Exp[-I #[[3]] $ladderHamiltonian[#[[1]], #[[2]]]] & /@ fs)

$elements = {{{0, 0}, {0, 0}}, {{1, 0}, {0, 0}}, {{0, 0}, {0, 1}}, {{1, 1}, {1, 0}}, {{2, 0}, {0, 1}}};

$maxDeviation[u_, ref_] := Max[Abs[N[BosonicMatrixElement[#, u, $v]] & /@ $elements - ref]]

(* mode 1 stable, mode 2 slowly unstable, coupled by hopping *)
$stableUnstable = {{1, 1/5, 0, 0}, {1/5, 1/5, 0, 0}, {0, 0, 1, 1/5}, {0, 0, 1/5, -1/10}};
$positivePair = {{2, 0, 1/2, 1/5}, {0, 3/2, 1/3, 0}, {1/2, 1/3, 1, 0}, {1/5, 0, 0, 2}};
$beamSplitter = {{1, 1/2, 0, 0}, {1/2, 1, 0, 0}, {0, 0, 1, 1/2}, {0, 0, 1/2, 1}};

$drivenPair = {{$stableUnstable, {1/5, 0, 0, 1/7}, 3.}, {$positivePair, {0, 1/4, 0, 0}, 0.7}};
$drivenPairReference = {-0.7467243451463599 - 0.43039793046186015 I, 0.13160648958000903 + 0.223990735622228 I,
    0.20052522461341737 - 0.14187267874171391 I, -0.03877012693674745 - 0.013468166173597808 I,
    -0.16203576034039668 - 0.03846761311333428 I};

$threeFactors = {{$beamSplitter, {0, 0, 0, 0}, 0.8}, {$positivePair, {0, 0, 1/3, 0}, 0.5}, {$stableUnstable, {0, 0, 0, 0}, 2.}};
$threeFactorsReference = {-0.8377746626374324 - 0.4376830173787028 I, -0.0803210359811205 + 0.04015903324321603 I,
    -0.022860974103617624 - 0.025797848764919563 I, -0.057535161914093934 - 0.058351842674310206 I,
    0.04425001991696098 - 0.05160224948887835 I};

(* vacuum amplitudes of e^(-I t H_stableUnstable) at t = 5 and t = 8, where the principal root has the wrong sign *)
$vacuumAt5 = -0.7674399864766895 - 0.4436982150841681 I;
$vacuumAt8 = -0.38171389841195663 + 0.6536219216667478 I;


BeginTestSection["BosonicExpOrder - products of coupled Gaussian exponentials"]

VerificationTest[
    $maxDeviation[BosonicExpOrder[$product[$drivenPair], $v], $drivenPairReference],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-9 &),
    TestID -> "GaussianProduct-DrivenPair"
]

VerificationTest[
    $maxDeviation[BosonicExpOrder[$product[$drivenPair], $v, "Ordering" -> "Antinormal"], $drivenPairReference],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-9 &),
    TestID -> "GaussianProduct-DrivenPairAntinormal"
]

VerificationTest[
    $maxDeviation[BosonicExpOrder[$product[$threeFactors], $v], $threeFactorsReference],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-9 &),
    TestID -> "GaussianProduct-ThreeFactors"
]

(* the evolution split in two factors keeps the root continued through both: e^(-2 I H) e^(-3 I H) and
   e^(-4 I H) e^(-4 I H) give the vacuum amplitudes of e^(-5 I H) and e^(-8 I H) *)
VerificationTest[
    With[{h = $ladderHamiltonian[$stableUnstable, {0, 0, 0, 0}]},
        {Abs[N[BosonicVEV[BosonicExpOrder[Exp[-2. I h] ** Exp[-3. I h], $v], $v]] - $vacuumAt5],
         Abs[N[BosonicVEV[BosonicExpOrder[Exp[-4. I h] ** Exp[-4. I h], $v], $v]] - $vacuumAt8]}],
    {0., 0.},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-9 &),
    TestID -> "GaussianProduct-SplitEvolutionSign"
]

(* the product root continued along a list of generators equals the root of the single generator when they add up *)
VerificationTest[
    With[{m = {{-I, 1/2}, {-1/2, I}}},
        BosonicDetRoot[{3 m, 4 m}, Det[MatrixExp[N[7 m]][[2 ;;, 2 ;;]]]] - BosonicDetRoot[7 m, Det[MatrixExp[N[7 m]][[2 ;;, 2 ;;]]]]],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-10 &),
    TestID -> "GaussianProduct-RootAlongFactors"
]

EndTestSection[]
