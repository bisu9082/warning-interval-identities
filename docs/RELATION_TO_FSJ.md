# Relation to the earlier fire-safety manuscript

This repository accompanies a manuscript submitted to Reliability Engineering &
System Safety. An earlier manuscript by the same authors used the same 160-event
NIST calorimetry corpus and was submitted to Fire Safety Journal, where it was
rejected; it is not published and is not archived here.

What carries over from that work: the corpus, the alerting rule, the composite
pipeline that produced the advantage being audited, and the identity relating
the unclipped and clipped summaries.

What is new here and has no counterpart in the earlier manuscript:

- the second identity, decomposing a reported difference into the parts
  contributed by units with and without a reference time
- the finding that units which never reach the threshold are given the end of
  their record as a substituted reference, and the measurement of what that does
- the restriction to units where the reference exists, with a size-matched
  control over 2000 random subsets
- the tenability threshold sweep and the sign change it produces
- the characterisation of two public benchmarks by reach ratio and post-event
  observation
- the quantity dictionary and its checking script
- the separation of the composite and factorial pipelines, which the earlier
  manuscript did not state

The earlier manuscript quoted a value of 290.5 s from the composite pipeline
alongside factorial results without recording that the two pipelines differ in
descriptor count, forest size and dose integration grid. That separation is
stated in the present manuscript and enforced by the checking script here.
