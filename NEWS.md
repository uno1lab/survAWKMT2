# survAWKMT2 version 1.0.2 (2026-12-27)
### Changes
* AWKMT2() now stops with an error if tau exceeds the last observed time (including censored observations) in either group.
* With method="permutation", AWKMT2() now stops with an error if the last observed time in either permuted group is shorter than tau in any permutation.
* With method="permutation", AWKMT2() now stops with an error if the test statistic (V1 or V2) is the same in all permutations.
* Fixed a bug in the calculation of V1. This correction does not affect the calculation of V2.
* Fixed the handling of ties when calculating p-values for individual values of c, consistent with Uno et al. (2015). This change may affect p-values based on both V1 and V2.
* AWKMT2() now checks its input arguments and whether any events were observed before tau, and gives an error or a warning if there is a problem.
* Updated the documentation and the value of tau in the examples.

# survAWKMT2 version 1.0.1 (2022-06-11)
### Minor edits
* Fixed a bug in the funcKM2 function.
* Removed unnecessary parameters from the funcKM2 function.
* Defined variable names for 'indata' in the AWKMT2 function.  

# survAWKMT2 version 1.0.0 (2016-11-24)
* Initial release