(* C1: massless identical-scalar spin-2 coupling baseline.
   First mass level z = m_*^2 = 1: J = 0, 2.
   Remaining even-spin spectrum: z >= mgapSq > 1.
   Maximize a2 = R_2(z=1)/g2 in units m_*^2 = 1.
   Usage: wolframscript -file test22_C1.m 3 8 8
   Arguments: continuum gap squared (exact), maximum null degree, D.
   Same sampling grid and PMP architecture as test21_E1.m. *)
fileDir = DirectoryName[ExpandFileName[$InputFileName]];
If[Get[FileNameJoin[{fileDir, "..", "SDPB.m"}]] === $Failed, Exit[1]];

mA = 0; mB = 0;
npts = 150; prec = 1000; workPrec = prec + 40;
spins = Select[Join[Range[0, 200], Flatten[{#, # + 1} & /@ {400, 1000, 10000, 50000}]], EvenQ];
mgapSq = If[Length[$ScriptCommandLine] >= 2, ToExpression[$ScriptCommandLine[[2]]], 3];
maxDegree = If[Length[$ScriptCommandLine] >= 3, ToExpression[$ScriptCommandLine[[3]]], 8];
dim = If[Length[$ScriptCommandLine] >= 4, ToExpression[$ScriptCommandLine[[4]]], 8];
If[!NumericQ[mgapSq] || !TrueQ[Im[mgapSq] == 0] || !FreeQ[mgapSq, _Real] ||
   !TrueQ[mgapSq > 1] || !IntegerQ[maxDegree] || maxDegree < 0 ||
   !IntegerQ[dim] || dim < 4, Print["Use exact gap squared > 1, nonnegative degree, D >= 4."]; Exit[1]];

(* v=(s-u)/2, sigma2=s^2+t^2+u^2, sigma3=stu.
   lambda_(2k,q) = integral rho KLambda; all positive PW factors absorbed in rho. *)
ClearAll[KLambda, lam20, lam21, lam40, Lspin];
Lspin[d_, j_] := j (j + d - 3);
KLambda[d_, k_Integer?Positive, q_Integer?NonNegative, z_, j_] :=
  2/z^(2 k + q + 1) Sum[
    Product[(j - i) (j + d - 3 + i), {i, 0, ell - 1}]/
      (Pochhammer[(d - 2)/2, ell] Factorial[ell]) *
    (-1)^(q - ell) Pochhammer[2 k + 1, q - ell]/
      (2^(q - ell) Factorial[q - ell]), {ell, 0, q}];
lam20[z_, j_] := KLambda[dim, 1, 0, z, j];
lam21[z_, j_] := KLambda[dim, 1, 1, z, j];
lam40[z_, j_] := KLambda[dim, 2, 0, z, j];

(* All crossing nulls at each homogeneous degree n: left nullspace of
   the map from sigma2^a sigma3^b to reconstructible v^(2k)t^q. *)
ClearAll[nullRows, vv, tt, zz, jj];
nullRows[n_Integer] := Module[{pairs, basis, mat, ns, s2, s3},
  pairs = Table[{k, n - 2 k}, {k, 1, Floor[n/2]}];
  basis = Select[Flatten[Table[{a, b}, {a, 0, Floor[n/2]}, {b, 0, Floor[n/3]}], 1], 2 #[[1]] + 3 #[[2]] == n &];
  s2 = 2 vv^2 + 3 tt^2/2; s3 = -vv^2 tt + tt^3/4;
  If[pairs === {} || basis === {}, Return[{}]];
  mat = Table[Coefficient[Coefficient[Expand[s2^ab[[1]] s3^ab[[2]]], vv, 2 pair[[1]]], tt, pair[[2]]], {pair, pairs}, {ab, basis}];
  ns = NullSpace[Transpose[mat]];
  (* Fix sign/scale of first null to lambda22 - 3/2 lambda40. *)
  ns = (#/First[DeleteCases[#, 0]] &) /@ ns;
  ({n, #, pairs} &) /@ ns
];
nullData = Flatten[Table[nullRows[n], {n, 4, maxDegree}], 1];
nullKernels = (Expand[#[[2]].(KLambda[dim, #[[1]], #[[2]], 1, jj] & /@ #[[3]])]/zz^(#[[1]] + 1) &) /@ nullData;

(* Rows are {g2, isolated spin-2 residue, pure nulls...}/Kg2.
   Kg2 = 1/z^3 > 0.  Objective entry is zero for every continuum
   point and the isolated scalar, one only for isolated spin-2 (z=1).
   The isolated flag is explicit, not inferred from a numeric mass. *)
kernelVector = Join[{1, 0}, Expand[zz^3 #] & /@ nullKernels];
functionalDimension = Length[kernelVector];
ClearAll[couplingVector];
couplingVector[j_, m2_, isolated_] := ReplacePart[
    kernelVector /. {zz -> m2, jj -> j},
    2 -> If[TrueQ[isolated] && j === 2, 1, 0]];

If[!TrueQ[FullSimplify[lam20[zz,jj] == 2/zz^3]] ||
   !TrueQ[FullSimplify[lam21[zz,jj] == (4 Lspin[dim,jj]/(dim-2)-3)/zz^4]] ||
   !TrueQ[FullSimplify[lam40[zz,jj] == 2/zz^5]], Print["Observable kernel check failed."]; Exit[1]];
If[maxDegree >= 4 && !TrueQ[FullSimplify[First[nullKernels] == 2 Lspin[dim,jj](2 Lspin[dim,jj]-5 dim+4)/(dim (dim-2) zz^5)]], Print["Degree-4 null check failed."]; Exit[1]];
If[!TrueQ[couplingVector[0, 1, True] === Join[{1, 0}, ConstantArray[0, Length[nullData]]]] ||
   couplingVector[2, 1, True][[2]] =!= 1 ||
   couplingVector[2, mgapSq, False][[2]] =!= 0,
   Print["Isolated block check failed."]; Exit[1]];
Print["D = ", dim, ", continuum gap squared = ", mgapSq,
  ", nulls = ", Length[nullData], ", spins = ", Length[spins]];

PMP2SDP[datfile_, prec_: 600] := Module[
    {norm, obj, blk, pols, phiSamples, massSamples, massList, grid, isolatedBlocks, continuumBlocks},
    norm = Join[{0, -1}, ConstantArray[0, Length[nullData]]];
    obj = Join[{-1, 0}, ConstantArray[0, Length[nullData]]];

    phiSamples = N[Table[Pi/2 + Pi/2 Cos[(k + 1/2) Pi/npts], {k, 0, npts - 1}], prec + 40];
    massSamples = Sin[#/2]^2 & /@ phiSamples;
    (* Exact reference grid: no undefined suppMasses and no new nodes. *)
    massList[J_] := mgapSq/(1 - massSamples);

    blk[j_, m2_, y_, isolated_: False] := Module[{polys},
        polys = N[couplingVector[j, m2, isolated], prec];
        PositiveMatrixWithPrefactor[
            DampedRational[1, {}, 1/E, y],
            {{polys}}
        ]
    ];

    (* Distribute the local block definition as well as its dependencies. *)
    DistributeDefinitions[blk, couplingVector, kernelVector, zz, jj, PositiveMatrixWithPrefactor, DampedRational];
    grid = Flatten[Table[{j, m2}, {j, spins}, {m2, massList[j]}], 1];
    If[Length[grid] =!= npts Length[spins], Print["Invalid grid size."]; Exit[1]];
    isolatedBlocks = {blk[0, 1, x, True], blk[2, 1, x, True]};
    continuumBlocks = ParallelMap[blk[#[[1]], #[[2]], x] &, grid, Method -> "FinestGrained"];
    pols = Join[isolatedBlocks, continuumBlocks];
    If[Length[pols] =!= 2 + npts Length[spins], Print["Invalid block count."]; Exit[1]];
    If[!AllTrue[pols, Dimensions[#[[2]]] === {1, 1, functionalDimension} &], Print["Invalid block shape."]; Exit[1]];
    Print["Blocks = ", Length[pols], ", min sampled z = ", N[Min[grid[[All,2]]], 20]];
    Print["Normalization = ", norm, ", objective = ", obj];
    Print["SDPB objective V gives upper bound a2 <= -V (sampled)."];
    If[WritePmpJson[datfile, SDP[obj, norm, pols], prec, getAnalyticSampleData] === $Failed, Exit[1]];
    Print[datfile];
];

PMP2SDP[FileNameJoin[{fileDir, "n_pmp.json"}], 1000];
