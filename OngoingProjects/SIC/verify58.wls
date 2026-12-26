(* Standalone replay of the nine cyclotomic grids in Sections 3-10.
   Usage: wolframscript -f verify58.wls [dimension] [witness.json.gz]
   The witness and the Wolfram kernel are the only inputs. All arrays of
   polynomial coefficients are in ascending order. *)
(* Exact displacement labels. The period is d in odd dimensions and 2d in even dimensions. *)
sicRequire[test_, step_] := If[! TrueQ[test], Throw[Failure["SICWitness", <|
	"MessageTemplate" -> "The exact check failed at `1`.", "MessageParameters" -> {step}
|>], sicFailure]]

sicIndex[d_, {a_, b_}] := 1 + d Mod[a, d] + Mod[b, d]
sicSign[d_, {a_, b_}] := If[EvenQ[d], 1 - 2 Mod[a Quotient[b, d] + b Quotient[a, d], 2], 1]
sicTurn[d_, {a_, b_}] := {(d - 1) a - b, a}
sicOrbit[d_, v_] := With[{t = NestList[sicTurn[d, #] &, v, 2]}, Join[t, -t]]
sicNorm[d_, {a_, b_}] := a^2 - (d - 1) a b + b^2
sicLabels[d_] := Select[Rest[Tuples[Range[0, d - 1], 2]], First[Sort[Mod[sicOrbit[d, #], d]]] === # &]
sicImages[d_, {u_, v_}, {a_, b_}] := With[{z = {u a - v b, v a + (u - (d - 1) v) b}},
	{sicIndex[d, z], sicSign[d, z], sicIndex[d, -z], sicSign[d, -z]}
]

(* Lagrange numerator coefficients in ascending order. *)
sicPolynomial[xs_, m_] := Fold[Mod[Append[-#2 #1, 0] + Prepend[#1, 0], m] &, {1}, xs]
sicQuotient[f_, x_, m_] := Reverse[Rest[FoldList[Mod[#2 + x #1, m] &, 0, Reverse[Rest[f]]]]]
sicValue[f_, x_, m_] := Fold[Mod[#2 + x #1, m] &, 0, Reverse[f]]
sicDerivative[f_] := Range[Length[f] - 1] Rest[f]
sicCenter[x_, m_] := With[{h = Quotient[m, 2]}, Mod[x + h, m] - h]

(* All signed images are checked below, including labels with a stabilizer. *)
sicExpand[d_, labels_, values_, m_] := Module[{z, reciprocal, a, b, pairs, indices, signs, reps},
	sicRequire[Length[values] == Length[labels] && VectorQ[values, IntegerQ] &&
		0 < Min[values] && Max[values] < m, "Orbit data"];
	z = ConstantArray[0, d^2];
	z[[1]] = d + 1;
	reciprocal = Mod[(d + 1) PowerMod[values, -1, m], m];
	{a, b} = Transpose[labels];
	Do[
		pairs = s Nest[sicTurn[d, #] &, {a, b}, turn];
		indices = sicIndex[d, pairs];
		signs = sicSign[d, pairs];
		reps = If[s == 1, values, reciprocal];
		z[[indices]] = Mod[signs reps, m],
		{turn, 0, 2}, {s, {1, -1}}
	];
	z
]

sicCheckFrame[d_, z_, tau_, m_] := Module[{v, i, neg, rot, pow, ft, entries, slots, mat, target = d (d + 1)},
	sicRequire[Length[z] == d^2 && z[[1]] == d + 1 && VectorQ[z, IntegerQ], "Shape"];
	v = Transpose[Rest[Tuples[Range[0, d - 1], 2]]];
	i = sicIndex[d, v];
	neg = -v;
	rot = sicTurn[d, v];
	sicRequire[Max[Mod[z[[i]] z[[sicIndex[d, neg]]] sicSign[d, neg] - (d + 1), m]] == 0, "Reciprocity"];
	sicRequire[Max[Mod[z[[i]] - z[[sicIndex[d, rot]]] sicSign[d, rot], m]] == 0, "Rotation"];
	pow = PowerMod[tau, Range[0, 2 d - 1], m];
	ft = Table[pow[[1 + Mod[b j, 2 d]]], {b, 0, d - 1}, {j, 0, 2 d - 1}];
	slots = Flatten[Table[1 + 2 d Mod[a - b, d] + Mod[a + b + If[a < b, d, 0], 2 d],
		{a, 0, d - 1}, {b, 0, d - 1}]];
	entries = Mod[Flatten[Partition[z, d] . ft], m];
	mat = Partition[entries[[slots]], d];
	sicRequire[Mod[Tr[mat], m] == target && Max[Mod[mat . mat - target mat, m]] == 0, "Projector"]
]

sicFieldData[d_, data_, labels_] := Module[
	{dim, prime, m, tau, q, c, frames, period, rad, h, l, units, n, ms, tt, ws, t, pairs,
		e, phases, buckets, grids, rows, shift, rt, u, z, uq, xs, etas, group, f, zz, records, base},
	{dim, prime, m, tau, q, c, frames} = data;
	period = If[EvenQ[d], 2 d, d];
	rad = Times @@ Cases[FactorInteger[(d - 3) (d + 1)], {k_, _?OddQ} :> k];
	sicRequire[dim === d && 2 < prime < 2^32 && PrimeQ[prime] && prime > Max[rad, 2 d] && m > prime &&
		prime^IntegerExponent[m, prime] == m, "Modulus"];
	sicRequire[PowerMod[tau, d, m] == If[EvenQ[d], m - 1, 1] &&
		AllTrue[FactorInteger[period][[All, 1]], PowerMod[tau, period/#, prime] != 1 &], "Phase"];
	h = Length[q] - 1;
	l = Length[c] - 1;
	ms = Select[Range[Floor[(d - 1)/2]], CoprimeQ[#, d] &];
	units = Select[labels, CoprimeQ[sicNorm[d, #], period] &];
	n = Length[units]/l;
	sicRequire[IntegerQ[n] && h >= 2 && Length[ms] == l && Last[q] == {2, 0} &&
		AllTrue[q, Divisible[First[#]^2 - rad Last[#]^2, 4] &] &&
		c === CoefficientList[MinimalPolynomial[2 Cos[2 Pi/d], t], t], "Monic fields"];
	pairs = frames[[All, 1 ;; 2]];
	sicRequire[Length[frames] == 2 h && DuplicateFreeQ[Mod[pairs, prime]], "Base nodes"];
	tt = PowerMod[tau, Range[0, 2 d - 1], m];
	ws = Mod[tt[[1 + 2 ms]] + tt[[1 + 2 d - 2 ms]], m];
	sicRequire[DuplicateFreeQ[Mod[ws, prime]] && AllTrue[ws, sicValue[c, #, m] == 0 &], "Cyclotomic nodes"];
	e = Mod[sicNorm[d, #] & /@ units, 2 d];
	phases = Mod[tt[[1 + e]] + tt[[1 + Mod[-e, 2 d]]], m];
	buckets = Table[Flatten[Position[MapThread[Min, {Mod[e, d], Mod[-e, d]}], j]], {j, ms}];
	sicRequire[Min[Mod[phases, prime]] > 0 && AllTrue[buckets, Length[#] == n &], "Fibres"];
	records = Table[
		{rt, u} = pairs[[k]];
		uq = Mod[PowerMod[2, -1, m] (q . {1, rt}), m];
		sicRequire[Mod[rt^2, m] == rad && sicValue[uq, u, m] == 0 &&
			sicValue[sicDerivative[uq], u, prime] != 0, "Class nodes"];
		z = sicExpand[d, labels, frames[[k, 3]], m];
		sicCheckFrame[d, z, tau, m];
		zz = z[[sicIndex[d, Transpose[units]]]];
		xs = Mod[phases (zz + (d + 1) PowerMod[zz, -1, m]), m];
		etas = Mod[2 phases zz - xs, m];
		sicRequire[Min[Mod[etas, prime]] > 0, "Quadratic split"];
		base = Mod[Flatten[Outer[Times, {rad, rt}, sicQuotient[uq, u, m]]], m];
		grids = Table[
			group = xs[[b]];
			sicRequire[DuplicateFreeQ[Mod[group, prime]], "Simple roots"];
			f = sicPolynomial[group, m];
			{Most[f], sicQuotient[f, #, m] & /@ group},
			{b, buckets}
		];
		{z, etas, base, grids[[All, 1]], grids[[All, 2]]},
		{k, 2 h}
	];
	shift = {Transpose[records[[All, 3]]], Transpose[sicQuotient[c, #, m] & /@ ws]};
	rows = Catenate[records[[All, 4]]];
	{rad, units, buckets, phases, records, shift, sicLift[rows, shift, m]}
]

sicLift[rows_, {base_, phase_}, m_] := Module[{l = Length[phase], width = Length[First[rows]], first},
	first = Mod[base . Partition[Flatten[rows], l width], m];
	sicCenter[Catenate[(phase . Partition[#, width]) & /@ first], m]
]

(* Column multiplication matrices in the basis r^a u^i and in the power basis of w. *)
sicCompanion[f_] := Transpose[Append[Rest[IdentityMatrix[Length[f] - 1]], -Most[f]]]
sicPowers[a_, n_] := NestList[a . # &, IdentityMatrix[Length[a]], n - 1]
sicTraceGram[basis_] := (Flatten /@ basis) . Transpose[Flatten[Transpose[#]] & /@ basis]

sicDegreeBound[traces_] := Module[{n = Length[traces], b = 1, degree, low, high, mid},
	Do[
		degree = 2 (n + 1 - i);
		If[traces[[i]] > b^degree,
			low = b;
			high = 2^Ceiling[IntegerLength[traces[[i]], 2]/degree];
			While[high - low > 1,
				mid = Quotient[high + low, 2];
				If[mid^degree >= traces[[i]], high = mid, low = mid]
			];
			b = high
		],
		{i, n}
	];
	2 b
]

sicMonic[rad_, q_, c_, lower_, scale_] := Module[
	{h = Length[q] - 1, l = Length[c] - 1, a, b, r, u, w, basis, powers, left, right, gram, gw,
		traces, coeff, mult, t, zero, id, v, cols},
	id = IdentityMatrix[h];
	zero = 0 id;
	r = ArrayFlatten[{{zero, rad id}, {id, zero}}];
	a = sicCompanion[q[[All, 1]]/2];
	b = Transpose[Append[ConstantArray[0, {h - 1, h}], -Most[q[[All, 2]]]/2]];
	u = ArrayFlatten[{{a, rad b}, {b, a}}];
	w = sicCompanion[c];
	powers = sicPowers[u, h];
	basis = Join[powers, (r . # &) /@ powers];
	gram = sicTraceGram[basis];
	sicRequire[AllTrue[Range[2 h], Det[gram[[1 ;; #, 1 ;; #]]] > 0 &], "Totally real base"];
	gw = sicTraceGram[sicPowers[w, l]];
	left = Inverse[rad Flatten[Transpose[MapThread[Times, {Range[h], Rest[q]}]]] . basis];
	right = Transpose[Inverse[sicDerivative[c] . sicPowers[w, l]]];
	(* Each coefficient of w is checked before substitution of the integral w. *)
	cols = Partition[#, l] & /@ Transpose[lower];
	traces = Table[
		coeff = left . col . right;
		Do[
			mult = (scale v) . basis;
			sicRequire[VectorQ[CoefficientList[CharacteristicPolynomial[mult, t], t], IntegerQ], "Integrality"],
			{v, Transpose[coeff]}
		];
		Tr[Transpose[coeff] . gram . coeff . gw],
		{col, cols}
	];
	sicRequire[Min[traces] >= 0, "Trace squares"];
	sicDegreeBound[traces]
]

(* Locate roots by integer Newton iteration on a dyadic grid. Acceptance uses
   opposite exact endpoint signs, not the convergence of the iteration. *)
sicRootProposal[coeff_, initial_, s_] := Module[{x = initial s, y, f, df, value},
	value[a_] := Fold[Quotient[#1 x, s] + #2 &, 0, Reverse[a]];
	Do[
		f = value[coeff];
		df = value[sicDerivative[coeff]];
		sicRequire[df != 0, "Root derivative"];
		y = x - Quotient[s f, df];
		If[Abs[x - y] <= 1, Break[]];
		x = y,
		{60}
	];
	x
]

sicHomogeneous[f_, x_, s_] := f . Table[x^j s^(Length[f] - j - 1), {j, 0, Length[f] - 1}]
sicQuadraticSign[{a_, b_}, rad_] := If[Sign[a] == Sign[b], Sign[a], Sign[a - b] Sign[a^2 - rad b^2]]

sicPhysical[d_, rad_, q_, c_, lower_, {uStart_, numerator_}] := Module[
	{h = Length[q] - 1, l = Length[c] - 1, s = 2^1664, r, u, w, sign, lead, co, err,
		row, endpoint, xs, n = Length[First[lower]], vector, width = 10^12, den = 10^6, margin},
	r = -Floor[Sqrt[rad s^2]];
	u = sicRootProposal[q . {s^2, -Floor[Sqrt[rad s^4]]}, uStart, s];
	w = sicRootProposal[c s^2, 2, s];
	sign[a_] := sicQuadraticSign[{1, -1} (sicHomogeneous[#, a, s] & /@ Transpose[q]), rad];
	sicRequire[sign[u - width] sign[u + width] == -1, "Real class root"];
	sicRequire[sicHomogeneous[c, w - width, s] sicHomogeneous[c, w + width, s] < 0, "Real phase root"];
	lead = rad Flatten[Outer[Times, Flatten[Transpose[MapThread[Times, {Range[h], Rest[q]}]]], sicDerivative[c]]];
	row = MapThread[Append, {lower, lead}];
	(* For a monomial of degree k the product rule bounds the change on
	   the box by k times the largest product times width/s. *)
	vector = Flatten[Table[Quotient[r^a u^i w^j s, s^(a + i + j)],
		{a, 0, 1}, {i, 0, h - 1}, {j, 0, l - 1}]];
	err = 1 + width (h + l) (2 + Ceiling[Abs[r]/s]) (2 + Ceiling[Abs[u]/s])^h (2 + Ceiling[Abs[w]/s])^l;
	co = vector . row;
	margin = err Total[Abs[row]];
	xs = {numerator, numerator + 1};
	endpoint[a_] := With[{v = Table[a^j den^(n - j), {j, 0, n}]},
		sicRequire[Abs[v . co] > Abs[v] . margin, "Real fibre sign"];
		Sign[v . co]
	];
	sicRequire[Times @@ (endpoint /@ xs) == -1 && s Max[xs^2] < 4 (d + 1) den^2 (2 s + w - width),
		"Imaginary square root"];
	Print["Floor of 10^6 times the u and w bracket endpoints = ",
		Floor[den {{u - width, u + width}, {w - width, w + width}}/s]];
	Print["Signs of G at x endpoints = ", endpoint /@ xs];
	(* Section 8 additionally checks uniqueness in the d = 58 bracket. *)
	If[d != 58, Return[True]];
	(* Taylor expansion of G' on the full x interval, with the same error
	   allowance for the r,u,w box. Prove the constant term dominates. *)
	Module[{matrix, center, error},
		matrix = Table[If[j >= i, j Binomial[j - 1, i - 1] First[xs]^(j - i) den^(n - j), 0],
			{i, n}, {j, n}];
		center = matrix . Rest[co];
		error = Abs[matrix] . Rest[margin];
		sicRequire[Abs[First[center]] > Total[Abs[Rest[center]]] + Total[error], "Simple real root"]
	]
]


(* Section 10. Prime, exponent, denominator multiplier, Newton start for u,
   lower endpoint numerator for x (denominator 10^6). *)
sicCases = <|
	58 -> {119178401, 134, 1, -338, -30675468},
	60 -> {133831921, 119, 3, -60, -31181155},
	64 -> {122645249, 119, 1, -915, -32184542},
	66 -> {173225977, 127, 3, -215, -32677758},
	68 -> {120992401, 123, 1, -396, -33161275},
	69 -> {106078669, 120, 3, -138, -31601972},
	70 -> {102790801, 128, 1, -392, -33666670},
	72 -> {102941569, 134, 3, -7, -34131904},
	75 -> {116866801, 143, 3, -223, -33125972}
|>;

(* Apply the two Lagrange transforms in blocks. Keep only the largest
   absolute coefficient for each power of x after accounting for the base. *)
sicBatch[records_, buckets_, phase_, shift_, maps_, parity_, m_] := Module[
	{z, eta, values, f, g, t, ix, ixn, s, sn, matrices},
	{ix, s, ixn, sn} = Transpose[maps];
	matrices = Table[
		z = rec[[1]];
		eta = rec[[2]];
		values = Table[
			f = z[[ix[[i]]]] s[[i]];
			g = z[[ixn[[i]]]] sn[[i]];
			t = 1 + (phase[[i]] - 1) parity;
			Join[(f + g) t, (f - g) Mod[eta[[i]] t, m]],
			{i, Length[maps]}
		];
		values = Mod[values, m];
		Table[
			Flatten[Mod[Transpose[values[[buckets[[j]]]]] . rec[[5, j]], m]],
			{j, Length[buckets]}
		],
		{rec, records}
	];
	sicLift[Catenate[matrices], shift, m]
]

sicEstimates[d_, rad_, q_, c_, lower_, x_, scale_, ab_] := Module[
	{h = Length[q] - 1, l = Length[c] - 1, n = Length[First[lower]], r, u, eta,
		lead, wt, f, den, num, v, j = d + 1, qa},
	r = Floor[Sqrt[rad]] + 1;
	qa = Abs[q] . {1, r};
	u = sicDegreeBound[Most[qa]^2];
	lead = 2 rad (sicDerivative[qa] . u^Range[0, h - 1]) (sicDerivative[Abs[c]] . 2^Range[0, l - 1]);
	wt = Flatten[Outer[Times, {1, r}, u^Range[0, h - 1], 2^Range[0, l - 1]]];
	f = Append[wt . Abs[lower], lead];
	eta = x + 4 j;
	den = 4 eta (sicDerivative[f] . x^Range[0, n - 1]);
	If[ab === None, Return[wt]];
	v = ab . x^Range[0, n - 1];
	num = Max[j den, 2 ({eta, 1} . v)];
	(d^2 num^2 + d j num den + j den^2) scale^(2 n)
]

sicVerifyCyclotomic[d_, data_] := Module[
	{labels = sicLabels[d], m, q, c, rad, units, buckets, phases, records, shift, f, scale, n, x, weights, ab, hi, maps, parity,
		cols, bounds, lim, lo, size, block},
	{m, q, c} = data[[{3, 5, 6}]];
	{rad, units, buckets, phases, records, shift, f} = sicFieldData[d, data, labels];
	scale = sicCases[d][[3]];
	n = Length[First[f]];
	sicRequire[Length[labels] == (d^2 + 2 GCD[3, d] + GCD[2, d]^2 - 4)/6 &&
		Length[units] == n Length[buckets], "Grid dimensions"];
	Print[Length[records], " frames, ", Length[records] Length[buckets], " fibres, ",
		n, " roots per fibre, ", Length[labels], " label representatives"];
	sicPhysical[d, rad, q, c, f, Take[sicCases[d], -2]];
	x = sicMonic[rad, q, c, f, scale];
	Print["Uniform bound on |x| = ", x];
	weights = sicEstimates[d, rad, q, c, f, x, scale, None];
	ab = ConstantArray[0, {2, n}];
	size = If[Length[records] > 10, 5, 10];
	Do[
		hi = Min[Length[labels], lo + size - 1];
		block = Transpose[labels[[lo ;; hi]]];
		maps = sicImages[d, #, block] & /@ units;
		parity = If[OddQ[d], ConstantArray[0, hi - lo + 1], Mod[Total[block] + Times @@ block, 2]];
		cols = sicBatch[records, buckets, phases, shift, maps, parity, m];
		bounds = Partition[Partition[weights . Abs[cols], n], hi - lo + 1];
		ab = MapThread[Max, {ab, (Max /@ Transpose[#] &) /@ bounds}, 2],
		{lo, 1, Length[labels], size}
	];
	lim = sicEstimates[d, rad, q, c, f, x, scale, ab];
	sicRequire[lim < m, "Lifting bound"];
	Print["Residual bound = ", lim];
	Print["Bound and modulus digits = ", {IntegerLength[lim], IntegerLength[m]}];
	True
]

args = Rest[$ScriptCommandLine];
dimension = 58;
If[args =!= {} && StringMatchQ[First[args], DigitCharacter ..],
	dimension = FromDigits[First[args]];
	args = Rest[args]
];
If[Length[args] > 1 || ! KeyExistsQ[sicCases, dimension],
	Print["Supported cyclotomic dimensions ", Keys[sicCases]]; Exit[2]];
witness = If[args =!= {}, First[args],
	FileNameJoin[{DirectoryName[$InputFileName], "frames" <> IntegerString[dimension] <> ".json.gz"}]];
{prime, exponent} = Take[sicCases[dimension], 2];
result = MemoryConstrained[Block[{$AllowInternet = False}, Check[Catch[
	sicRequire[FileExistsQ[witness], "File"];
	data = Import[witness, {"GZIP", "RawJSON"}];
	sicRequire[MatchQ[data, {dimension, prime, _Integer, _Integer, {{_Integer, _Integer} ..},
		{__Integer}, {{_Integer, _Integer, {__Integer}} ..}}] && data[[3]] == prime^exponent, "Input"];
	Print["SHA-256 = ", FileHash[witness, "SHA256", "HexString"]];
	sicVerifyCyclotomic[dimension, data],
	sicFailure, Function[{v, tag}, Print["Failed check: ", v["MessageParameters"]]; False]
], False]], 1300000000, $Failed];
If[! TrueQ[result], Exit[1]];
Print["PASS verify", dimension];
Exit[0]
