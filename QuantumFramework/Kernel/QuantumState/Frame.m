Package["Wolfram`QuantumFramework`"]

PackageImport["Wolfram`Arrays`"]

PackageScope["ketBraMatrix"]
PackageScope["fromKetBraMatrix"]
PackageScope["fromKet"]
PackageScope["quditElements"]
PackageScope["frameMatrix"]
PackageScope["frameGram"]
PackageScope["inverseGram"]
PackageScope["skewMatrixStateQ"]
PackageScope["mapKetBra"]
PackageScope["computationalFrame"]
PackageScope["conjugatedByElements"]
PackageScope["timesElements"]
PackageScope["timesFrames"]
PackageScope["skewFrameQ"]
PackageScope["skewQudits"]
PackageScope["realInputsQ"]



(* A matrix state holds the matrix D of its density operator rho in the basis elements w_i: rho w_j = Sum_i D_ij w_i, so
   that D = W^-1 . rho . W for the matrix W whose columns are the w_i. Trace, eigenvalues, powers and partial traces of rho
   are those of D in any invertible frame, orthonormal or not.

   A transpose, or the bending of a density matrix into a vector, acts on kets and bras separately, and reads the
   components C of rho = Sum_ij C_ij |w_i><w_j|, C = W^-1 . rho . W^-1^dagger, those of |v><v| being v.v^dagger. The two
   are related by the inner products G_ij = <w_i|w_j> of the basis elements, D = C . G, and are the same matrix in an
   orthonormal frame. W and G are Kronecker products over the qudits, so that D can be turned into C on some of the qudits
   only: an operation that leaves a qudit alone keeps the numbers of D for that qudit. ketBraMatrix gives C for a state, and
   fromKetBraMatrix gives D from C, on the given qudits or on all of them. round takes the products for C in nearly
   parallel elements. *)
ketBraMatrix[qs_, qudits_ : All, round_ : guarded] := With[{d = qs["DensityMatrix"], skew = If[qs["MatrixQ"], skewQudits[qs["Basis"], qudits], {}]},
    Which[
        skew === {},
        d,
        nearlyParallelQ[d, qs["Basis"], skew],
        round[timesFrames[#[d], qs["Basis"], skew, inverseGram, #] &, d, {qs["Basis"] -> skew}],
        sequentialFrameQ[d, qs["Basis"]],
        With[{inverse = frameMatrix[qs["Basis"], skew, MatrixInverse]}, d . inverse . ConjugateTranspose[inverse]],
        True,
        expandedMatrix[d . frameMatrix[qs["Basis"], skew, MatrixInverse @* gramMatrix]]
    ]
]

fromKetBraMatrix[c_, qb_, qudits_ : All] := With[{skew = skewQudits[qb, qudits]},
    Which[
        skew === {},
        c,
        nearlyParallelQ[c, qb, skew],
        guardedIn[timesFrames[#[c], qb, skew, ConjugateTranspose[#] . # &, #] &, c, {qb -> skew}, qb -> skew, MatrixInverse],
        sequentialFrameQ[c, qb],
        With[{w = frameMatrix[qb, skew]}, c . ConjugateTranspose[w] . w],
        True,
        expandedMatrix[c . frameMatrix[qb, skew, gramMatrix]]
    ]
]

(* D for |v><v|: v times the components <v|w_j> *)
fromKet[v_, qb_] := With[{skew = skewQudits[qb, All]},
    Which[
        skew === {},
        KroneckerProduct[v, Conjugate[v]],
        nearlyParallelQ[v, qb, skew],
        guardedIn[KroneckerProduct[#[v], First @ timesFrames[#[ArrayReshape[Conjugate[v], {1, Length[v]}]], qb, skew, ConjugateTranspose[#] . # &, #]] &, v, {qb -> skew}, qb -> skew, MatrixInverse],
        sequentialFrameQ[v, qb],
        With[{w = frameMatrix[qb, skew]}, KroneckerProduct[v, Conjugate[w . v] . w]],
        True,
        KroneckerProduct[v, Conjugate[v] . frameMatrix[qb, skew, gramMatrix]]
    ]
]

(* The products of an exact numeric matrix are multiplied out where that shortens them: left nested, the radicals of a
   mixed basis grow with each operation, to millions of terms after a measurement. *)
expandedMatrix[m_] := If[ArrayQ[m, 2, NumericQ] && Precision[m] === Infinity,
    SparseArray[Map[With[{e = Expand[#]}, If[LeafCount[e] < LeafCount[#], e, #]] &, Normal[m], {2}]],
    m
]

(* The matrix of the basis elements of each qudit, the outputs first. The elements of an input are the columns of W^-1^T,
   the vector form of Out . S . In^-1. The elements are given to read before that inverse is taken. *)
quditElements[qb_, read_ : Identity] := Join[
    If[qb["OutputQudits"] == 0, {}, read[Normal[#["ReducedMatrix"]]] & /@ qb["Output"]["Decompose"]],
    If[qb["InputQudits"] == 0, {}, Transpose[Inverse[read[Normal[#["ReducedMatrix"]]]]] & /@ qb["Input"]["Decompose"]]
]

(* f of the matrix of the elements on the given qudits, and the identity on the others *)
frameMatrix[qb_, qudits_, f_ : Identity, read_ : Identity] := KroneckerProduct @@ Append[
    MapIndexed[If[MemberQ[qudits, First[#2]], f[#1], IdentityMatrix[Length[#1], SparseArray]] &, quditElements[qb, read]],
    {{1}}
]

(* the inner products of the elements, the columns of w *)
gramMatrix[w_] := With[{g = ConjugateTranspose[w] . w}, If[MatrixQ[g, NumericQ] && Precision[g] === Infinity, Map[RootReduce, g, {2}], g]]

frameGram[qb_] := frameMatrix[qb, skewQudits[qb, All], gramMatrix]

skewMatrixStateQ[qs_] := qs["MatrixQ"] && skewFrameQ[qs["Basis"]]

(* The matrix state in the basis qb whose components on the given qudits, from ketBraMatrix, are those of qs with f
   applied. The qudits take the numbers newQudits in the result. *)
mapKetBra[f_, qs_, qb_, qudits_, newQudits_] := Which[
    qs["VectorQ"],
    mapKetBra[f, qs["MatrixState"], qb, qudits, newQudits],
    (* a state whose numbers all stay as they are keeps its container, which can be a function not yet evaluated *)
    f === Identity && skewQudits[qs["Basis"], qudits] === skewQudits[qb, newQudits] === {},
    QuantumState[qs["State"], qb],
    nearlyParallelQ[qs["DensityMatrix"], qs["Basis"], qudits],
    QuantumState[
        guardedIn[
            read |-> timesFrames[
                f @ timesFrames[read[qs["DensityMatrix"]], qs["Basis"], qudits, inverseGram, read],
                qb, newQudits, ConjugateTranspose[#] . # &, read
            ],
            qs["DensityMatrix"], {qs["Basis"] -> qudits, qb -> newQudits}, qb -> All, MatrixInverse
        ],
        qb
    ],
    True,
    QuantumState[fromKetBraMatrix[f[ketBraMatrix[qs, qudits]], qb, newQudits], qb]
]
mapKetBra[f_, qs_, qb_, qudits_ : All] := mapKetBra[f, qs, qb, qudits, qudits]

(* the inverse of the inner products of the elements *)
inverseGram[w_] := With[{inverse = MatrixInverse[w]}, inverse . ConjugateTranspose[inverse]]

(* W . d . W^-1 on the given qudits, the matrix d written in the computational basis there *)
computationalFrame[d_, qb_, qudits_] := If[nearlyParallelQ[d, qb, qudits],
    guarded[conjugatedByElements[#[d], qb, qudits, Identity, MatrixInverse, #] &, d, {qb -> qudits}],
    expandedMatrix[frameMatrix[qb, qudits] . d . frameMatrix[qb, qudits, MatrixInverse]]
]

(* f[W] . d . g[W] for the matrix W of the elements on the given qudits *)
conjugatedByElements[d_, qb_, qudits_, f_, g_, read_] :=
    Transpose @ timesElements[Transpose @ timesElements[d, qb, qudits, g, read], qb, qudits, Transpose @* f, read]

(* m times f of the matrix of the elements on the given qudits, one qudit after the other: with many digits the product with
   the frame of all qudits, or its inverse, takes a minute for ten qubits *)
timesElements[m_, qb_, qudits_, f_, read_] := Fold[#1 . frameMatrix[qb, {#2}, f, read] &, m, qudits]

(* the same without the qudits whose elements are orthonormal, for an f that is the identity there, as the inner products
   are, or where any orthonormal elements do for those qudits *)
timesFrames[m_, qb_, qudits_, f_, read_ : Identity] := timesElements[m, qb, skewQudits[qb, qudits], f, read]

realInputsQ[qb_] := qb["InputQudits"] == 0 || qb["Input"]["ComputationalQ"] || (
    ! AnyTrue[skewQudits[qb, All], GreaterThan[qb["OutputQudits"]]] &&
    With[{w = Normal[qb["Input"]["ReducedMatrix"]]}, If[MatrixQ[w, NumericQ], realElementsQ[w], provenZeroQ[w, Im, knownAboutSymbols[qb]]]]
)

realElementsQ[w_] := Switch[Precision[w],
    Infinity, Max[Abs[Im[N[w, 60]]]] < 10 ^ -50,
    MachinePrecision, Max[Abs[Im[N[w]]]] < 10 ^ -10,
    _, zeroInDigitsQ[Im[w]]
]

(* A frame whose elements are independent and not orthonormal, as the Wigner one. *)
skewFrameQ[qb_] := ! qb["ComputationalQ"] && skewQudits[qb, All] =!= {} && invertibleFrameQ[qb]

(* the qudits, among the given ones, whose elements are not orthonormal *)
skewQudits[qb_, qudits_] := If[ qb["ComputationalQ"],
    {},
    With[{skew = Flatten @ Position[skewElementsQ[Normal[#["ReducedMatrix"]], knownAboutSymbols[qb]] & /@ Join[
            If[qb["OutputQudits"] == 0, {}, qb["Output"]["Decompose"]],
            If[qb["InputQudits"] == 0, {}, qb["Input"]["Decompose"]]
        ], True]},
        If[qudits === All, skew, Intersection[skew, qudits]]
    ]
]
