using Opath, OpathFrontend

# Internal hooks are covered by the pinned three-package integration tests.
using OpathFrontend: _becke_partition_weights, _eval_local_ecp_gaussian_conv,
    _lrfep_box_omega, _lrfep_has_ecp, _lrfep_has_nonlocal_ecp,
    _lrfep_molecular_enclosure, _lrfep_stat_band
using Opath.Core:
    _erf_real, _erfc64, _lrfep_balance!, _lrfep_positive, _lrfep_with_precision, _r2_stopped_mark,
    _random_so3!, all_permutations, permutation_sign
