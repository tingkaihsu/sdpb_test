(* C2: shared neutral spin-2 residue, massless A,B, twice-subtracted.
   Usage: wolframscript -file test22_C2.m 3 3 8 6 8 S1
   Args: neutral gap squared, charged gap squared, pure degree,
         mixed degree (0 disables), D, S1/S2 (S2 adds charged J=2 at z=1).
   Same sampled PMP architecture as test22_C1.m. *)
fileDir = DirectoryName[ExpandFileName[$InputFileName]];
If[Get[FileNameJoin[{fileDir, "..", "SDPB.m"}]] === $Failed, Exit[1]];
mA = 0; mB = 0;
npts = 150; prec = 1000; workPrec = prec + 40;
chargedSpins = Join[Range[0, 200], Flatten[{#, # + 1} & /@ {400, 1000, 10000, 50000}]];
spins = Select[chargedSpins, EvenQ];
arg[i_, default_] := If[Length[$ScriptCommandLine] >= i, ToExpression[$ScriptCommandLine[[i]]], default];
mgapSq = arg[2, 3]; mcSq = arg[3, 3]; maxDegree = arg[4, 8]; mixedDegree = arg[5, 6]; dim = arg[6, 8];
setup = If[Length[$ScriptCommandLine] >= 7, $ScriptCommandLine[[7]], "S1"];
If[!(And @@ (Function[g, NumericQ[g] && FreeQ[g, _Real] && TrueQ[g > 1]] /@ {mgapSq, mcSq})) ||
   !(And @@ (Function[n, IntegerQ[n] && n >= 0] /@ {maxDegree, mixedDegree})) ||
   !IntegerQ[dim] || dim < 4 || !MemberQ[{"S1", "S2"}, setup],
   Print["Use exact gaps > 1, nonnegative degrees, D >= 4, S1/S2."]; Exit[1]];
chargedIsolated = If[setup === "S2", {0, 1, 2}, {0, 1}];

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

(* AABB(s,t) = ABAB(v=t+s/2,t'=s).  Include h_(0,n) in the
   coefficient map, but use only dispersively reconstructible rows. *)
ClearAll[angularCoeff, KNeutral, KCharged, mixedRows, ss, parity];
angularCoeff[d_, j_, ell_] := Product[(j-i)(j+d-3+i), {i,0,ell-1}]/
    (Pochhammer[(d-2)/2,ell] Factorial[ell]);
KNeutral[d_, p_, q_, z_, j_] := angularCoeff[d,j,q]/z^(p+q+1);
(* parity stands for (-1)^J; keep it symbolic until spin substitution. *)
KCharged[d_, p_, q_, z_, j_] := (-1)^p parity/z^(p+q+1) Sum[
    angularCoeff[d,j,ell] (-1)^(q-ell) Pochhammer[p+1,q-ell]/Factorial[q-ell], {ell,0,q}];
mixedRows[n_Integer] := Module[{ap,bp,basis,mat,ns},
    ap = Table[{k,n-2 k},{k,1,Floor[n/2]}];
    bp = Table[{p,n-p},{p,2,n}];
    basis = Range[0,Floor[n/2]];
    mat = Join[
      Table[Boole[pair[[1]] == k],{pair,ap},{k,basis}],
      Table[Coefficient[Coefficient[Expand[(tt+ss/2)^(2 k) ss^(n-2 k)],ss,pair[[1]]],tt,pair[[2]]],{pair,bp},{k,basis}]];
    ns = NullSpace[Transpose[mat]];
    If[Length[ns] =!= n-2, Print["Mixed null rank failed at degree ",n]; Exit[1]];
    (* Make first nonzero AABB coefficient +1, for degree-3 convention. *)
    ns = (#/First[DeleteCases[Drop[#,Length[ap]],0]] &) /@ ns;
    ({n,#,ap,bp} &) /@ ns
];
mixedData = Flatten[Table[mixedRows[n],{n,3,mixedDegree}],1];
(* Each row is {neutral coefficient, charged coefficient} before /Kg2. *)
mixedKernels = Map[Function[row, Module[{na,nb,ab,aa,ac},
    na=Length[row[[3]]]; nb=Length[row[[4]]];
    ab=Take[row[[2]],na]; aa=Drop[row[[2]],na];
    {Expand[aa.(KNeutral[dim,#[[1]],#[[2]],1,jj]& /@ row[[4]])]/zz^(row[[1]]+1),
     Expand[ab.(KLambda[dim,#[[1]],#[[2]],1,jj]& /@ row[[3]]) +
       aa.(KCharged[dim,#[[1]],#[[2]],1,jj]& /@ row[[4]])]/zz^(row[[1]]+1)}
]],mixedData];
np=Length[nullData]; nm=Length[mixedData];
zeroP=ConstantArray[0,np]; zeroM=ConstantArray[0,nm];
(* Vector {g2A,g2B,c2,pureA...,pureB...,mixed...}; all blocks divided
   by positive 1/z^3, including charged blocks for conditioning. *)
pureScaled = Expand[zz^3 #]& /@ nullKernels;
mixedPlus = (Expand[zz^3 #[[1]]]& /@ mixedKernels);
mixedMinus = (Expand[zz^3 #[[2]]]& /@ mixedKernels);
functionalDimension=3+2 np+nm;
ClearAll[neutralVector,chargedVector];
neutralVector[j_,m2_,isolated_] := Module[{a,b,c,p,m},
    p=pureScaled /. {zz->m2,jj->j}; m=mixedPlus /. {zz->m2,jj->j};
    a=Join[{1,0,0},p,zeroP,zeroM]; b=Join[{0,1,0},zeroP,p,zeroM];
    c=Join[{0,0,If[TrueQ[isolated] && j===2,1/2,0]},zeroP,zeroP,m/2];
    {{a,c},{c,b}}
];
chargedVector[j_,m2_] := {{Join[{0,0,0},zeroP,zeroP,
    mixedMinus /. {zz->m2,jj->j,parity->(-1)^j}]}};

(* Symbolic checks: pure baseline, degree-3 mixed row, scalar exchanges,
   charged vector exchange. *)
If[maxDegree>=4 && !TrueQ[FullSimplify[First[nullKernels] == 2 Lspin[dim,jj](2 Lspin[dim,jj]-5 dim+4)/(dim (dim-2) zz^5)]], Print["Pure degree-4 check failed"]; Exit[1]];
If[mixedDegree>=3 && !TrueQ[FullSimplify[First[mixedKernels] -
    {2 Lspin[dim,jj]/((dim-2) zz^4),
     (parity (2 Lspin[dim,jj]/(dim-2)-3)-4 Lspin[dim,jj]/(dim-2)+3)/zz^4}] === {0,0}], Print["Mixed degree-3 check failed"]; Exit[1]];
If[!AllTrue[mixedKernels, TrueQ[FullSimplify[#[[2]] /. {jj->0,parity->1}] == 0]&], Print["Charged scalar check failed"]; Exit[1]];
If[!AllTrue[mixedKernels, TrueQ[FullSimplify[#[[2]] /. {jj->1,parity->-1}] == 0]&], Print["Charged vector check failed"]; Exit[1]];
If[!AllTrue[mixedKernels, TrueQ[FullSimplify[#[[1]] /. jj->0] == 0]&], Print["Neutral scalar check failed"]; Exit[1]];
If[neutralVector[2,1,True][[1,2,3]] =!= 1/2 || neutralVector[2,mgapSq,False][[1,2,3]] =!= 0,
   Print["Isolated objective check failed"]; Exit[1]];
Print["D = ",dim,", gaps squared = ",{mgapSq,mcSq},", setup = ",setup,
      ", pure nulls per sector = ",np,", mixed nulls = ",nm,", functional dimension = ",functionalDimension];

PMP2SDP[datfile_, prec_:600] := Module[
    {norm,obj,blk,pols,phiSamples,massSamples,massList,grid,chargedGrid,isolatedBlocks,continuumBlocks,chargedBlocks},
    norm=Join[{0,0,-1},ConstantArray[0,2 np+nm]];
    obj=Join[{-1,-1,0},ConstantArray[0,2 np+nm]];
    phiSamples=N[Table[Pi/2+Pi/2 Cos[(k+1/2) Pi/npts],{k,0,npts-1}],prec+40];
    massSamples=Sin[#/2]^2& /@ phiSamples;
    massList[gap_] := gap/(1-massSamples);
    blk[sector_,j_,m2_,y_,isolated_:False] := Module[{polys},
      polys=N[If[sector==="neutral",neutralVector[j,m2,isolated],chargedVector[j,m2]],prec];
      PositiveMatrixWithPrefactor[DampedRational[1,{},1/E,y],polys]
    ];
    DistributeDefinitions[blk,neutralVector,chargedVector,pureScaled,mixedPlus,mixedMinus,zeroP,zeroM,zz,jj,parity,PositiveMatrixWithPrefactor,DampedRational];
    grid=Flatten[Table[{j,m2},{j,spins},{m2,massList[mgapSq]}],1];
    chargedGrid=Flatten[Table[{j,m2},{j,chargedSpins},{m2,massList[mcSq]}],1];
    isolatedBlocks=Join[{blk["neutral",0,1,x,True],blk["neutral",2,1,x,True]},
      If[nm==0,{},(blk["charged",#,1,x,True]& /@ chargedIsolated)]];
    continuumBlocks=ParallelMap[blk["neutral",#[[1]],#[[2]],x]&,grid,Method->"FinestGrained"];
    (* With mixed nulls off, charged vectors are identically zero; omit
       these vacuous blocks (also omit individual zero blocks when on). *)
    chargedBlocks=If[nm==0,{},ParallelMap[blk["charged",#[[1]],#[[2]],x]&,chargedGrid,Method->"FinestGrained"]];
    If[Length[continuumBlocks]=!=npts Length[spins] || (nm>0 && Length[chargedBlocks]=!=npts Length[chargedSpins]),Print["Grid size failed"];Exit[1]];
    pols=Join[isolatedBlocks,continuumBlocks,chargedBlocks];
    If[!AllTrue[pols,MemberQ[{{1,1,functionalDimension},{2,2,functionalDimension}},Dimensions[#[[2]]]]&],Print["Block shape failed"];Exit[1]];
    pols=Select[pols,!AllTrue[Flatten[#[[2]]],TrueQ[#==0]&]&];
    Print["Blocks after removing identically zero constraints = ",Length[pols]];
    Print["Normalization = ",norm,", objective = ",obj];
    Print["SDPB objective V gives upper bound c2 <= -V (sampled)."];
    If[WritePmpJson[datfile,SDP[obj,norm,pols],prec,getAnalyticSampleData]===$Failed,Exit[1]];
    Print[datfile];
];
PMP2SDP[FileNameJoin[{fileDir,"n_pmp.json"}],1000];
