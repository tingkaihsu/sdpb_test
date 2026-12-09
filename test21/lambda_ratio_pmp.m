(* Sampled dual PMP for lambda21/lambda20, in the Im f convention. *)
fileDir = DirectoryName[ExpandFileName[$InputFileName]];
If[Get[FileNameJoin[{fileDir, "..", "SDPB.m"}]] === $Failed, Exit[1]];
mA = 1; mB = 3/2;
npts = 150; prec = 1000; workPrec = prec + 40;
spins = Join[Range[0, 200], Flatten[{#, # + 1} & /@ {400, 1000, 10000, 50000}]];
sPlus = (mA + mB)^2; sMinus = (mA - mB)^2;
s0 = mA^2/3 + mB^2; t0 = 4 mA^2/3;

phiSamples = N[Table[Pi/2 (1 + Cos[(k + 1/2) Pi/npts]), {k, 0, npts - 1}], workPrec];
energies = sPlus/(1 - Sin[phiSamples/2]^2);

(* delta = z0 - 1. Propagate e_j = 1 - P_(j-1)/P_j with positive terms.
   P'_j/P_j = j (delta + e_j)/(z0^2 - 1). Guard digits cover rounding. *)
sampleRatios[s_] := Module[
  {angularFactor, delta, offset, scale, e = 0, numerator, j = 0},

  angularFactor = 2 s/((s - sPlus) (s - sMinus));
  delta = angularFactor t0;
  offset = -3 mA^2/(2 (s - s0));
  scale = mA^2/(t0 (2 + delta));
  Table[
    While[j < spin,
      numerator = (2 j + 1) delta + j e;
      e = SetPrecision[numerator/(j + 1 + numerator), workPrec];
      j++
    ];
    offset + scale spin (delta + e),
    {spin, spins}]
];

ratios = sampleRatios /@ energies;
If[Dimensions[ratios] =!= {npts, Length[spins]} ||
   !MatrixQ[ratios, MatchQ[#, _Real] &], Print["Invalid kernel grid."]; Exit[1]];

checkLowSpins[s_, values_] := Module[{a, z, expected},
  a = 2 s/((s - sPlus) (s - sMinus));
  z = 1 + a t0;
  expected = mA^2 (a {0, 1/z, 6 z/(3 z^2 - 1)} - 3/(2 (s - s0)));
  Max[Abs[Take[values, 3] - expected]] < 10^-80
];

If[!And @@ MapThread[checkLowSpins, {energies, ratios}],
  Print["Low-spin kernel check failed."]; Exit[1]];
{energyIndex, spinIndex} = FirstPosition[ratios, Min[ratios]];
minEnergy = Min[energies];
thresholdSlope = -3 mA^2/(2 (sPlus - s0));
If[spins[[spinIndex]] != 0 || energies[[energyIndex]] != minEnergy ||
   !(Min[ratios] > thresholdSlope), Print["Minimum check failed."]; Exit[1]];
Print["Blocks = ", npts Length[spins], ", minimizing J = ", spins[[spinIndex]],
  ", s = ", N[minEnergy, 24], ", sampled objective = ", N[Min[ratios], 24],
  ", continuum limit = ", thresholdSlope];

blocks = (PositiveMatrixWithPrefactor[DampedRational[1, {}, 1/E, x],
    {{{1, #}}}] &) /@ Flatten[ratios];
output = FileNameJoin[{fileDir, "n_pmp.json"}];
If[WritePmpJson[output, SDP[{-1, 0}, {0, 1}, blocks], prec,
     getAnalyticSampleData] === $Failed, Exit[1]];
     
Print[output];
