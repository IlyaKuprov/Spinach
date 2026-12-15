# kernel/optimcon/hades_iter.m

[Source](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/optimcon/hades_iter.m) · [HADES paper, §2.4](https://arxiv.org/abs/2612.01801)

The numerical iteration called by `fmaxnewton` under `control.method='hades'`. On a randomly drawn ensemble group it measures the central slope and curvature along a unit Gaussian direction supported on 20% of the free input coordinates (at least one). Reusing the accepted centre on a retained group saves one propagation of the batch. Both probes, the centre, and all line-search trials in an iteration use the same physical weights.

The two-output callback receives the waveform in its original shape and the locally weighted spin system. Its first component minus the sum of its remaining components must be a repeatable, finite real number at fixed point and weights. The active mass normalises the physical average; SPINFORGE uses a fixed reference coil mass. Unlike its 1%-of-seed initialisation, Spinach uses an explicit initial step, retaining the bounds of one hundredth to one hundred times that step.

The projected slope enters bias-corrected ADAM moments. After one block of warm-up, signed curvature adjusts the base step toward the target curvature scale; the controller skips block starts. Up to six successive integer multiples of the step are tested. Only strict improvement is accepted, with no forced displacement after rejection. A tied extension is rejected and the current pulse, not the saved monitor incumbent, is returned. Unlike the deposited program there is no automatic RF clipping: use the appropriate documented waveform penalties or a suitable parameterisation.

The fixed-set monitor follows the running maximum on that set. After more than 100 checks, compare gain over the larger of 100 checks and the last third of the history with 1% of the total gain since the initial check. A zero total gain cannot trigger this relative rule. The iteration limit still applies. See [fmaxnewton](fmaxnewton.md) for checkpoint, reporting, and return semantics.
