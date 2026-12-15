# Speed up exact endpoint search without changing a single result

Use the slow exact binary search as the retained oracle. Add a new
candidate generator internal to CK. Approximate each endpoint radius in
binary64 without using raw speeds, independent audit reference speeds,
cached answers, or previously seen values. Check the maximum candidate
against both exact rational predicates and its immediate predecessor.
Try up to four neighbor steps in the indicated direction. Use the original
binary search on any unresolved case or exceptional approximation.
Always reject inadmissible states and time the same validations.

Require identical speed bits, split bits, predecessor certificates and
failures on all 4,080 standard vector faces and all 96 Euler companion
faces. Include slow-branch, near parallel, subnormal, zero, degenerate
and overflow inputs. Reject a wrong certificate. Use independent counts
of exact predicate calls to explain the change.

Measure *only* CK versus CK on this stage. Use a fresh set of input
pairs for both paths each trial, in identical order, supplied as binary64
values with the same physical fluxes. Freeze the generator and both
methods before timing. Keep all trials. Exclude input generation and
post-run comparisons symmetrically. Include input validation, all exact
arithmetic, proposal, fallback, certificate creation, and both signed
fluctuations. One process per campaign, one CPU thread, no concurrent
builds. Two independent campaigns. Each includes one warm-up per path,
then 12 matched pairs balanced across order. Record unique input hashes
across trials, wall times, medians and matched order-stratified bootstrap
95% intervals. Require lower bounds above 1.20 and both order medians
above 1.20 in each campaign. Label timing local and specific to this
operation. Lanyon provides no corresponding exact certificate routine.
Use 288 faces per timed batch, four per axis across all 72 vector
directions, shuffled. Select four distinct paired fixtures per axis
using seeded random samples without replacement within each trial
from the frozen 40 (including zeros). Unique batch hashes are mandatory,
though the same face may recur between batches. No per-input cache.
Compute shared physical flux arrays from independent exact polynomials,
rounded once per component. Both paths receive the identical arrays.
Record each trial's fallback count and histogram of neighbor steps.
Any bit disagreement, exceptional outcome or different certificate
on any timed input fails that campaign. A factor 1.20 requires at
least a meaningful 1/6 time reduction in the matched median ratio.

Separately repeat 12 balanced pairs per campaign with forced fallback
on the same distribution but fresh shuffled batches. Supply a deliberately
poor positive finite proposal after normal proposal work to exercise
all four neighbor adjustments and the fallback. Require every call to
fall back and CK optimized/oracle time at most 1.35 in the median and
both order medians per campaign. Record this as a stress test, not an
upper bound on any individual call. No favorable selection of trials.

Only valid archived pairs enter timed tests. Include zero-speed
pairs in both timing modes. In the stress mode force a large
positive proposal after proposal computation, even for zero speed.
Require fallback on every stress input. Keep rejected and overflow
controls outside timed samples. Use seeds 2026121501 and 2026121502
for the two campaigns. Use 20,000 bootstrap replicates per interval
with seed equal to campaign seed plus 100.
