# Batch lifetime and evaluation counts

A flat objective rejects every first trial. Five iterations of length-two blocks require 22 two-output calls: three batch centres, ten probes, five trials, three disjoint fixed-set checks, and one full evaluation. The recorded coordinates and weight columns distinguish these calls even if successive group draws repeat. The seeded draws visit both a singleton group and a two-member group, retaining the original weights on the selected support.
