% Compares two pulse optimisers on the adaptive 64-point alanine coil.
% Figure 3 (middle) of Lindale, Sarkar, and Reif, arXiv:2612.01801v1:
% 14,400 full-grid members and 800 per HADES objective. Table 1 lists
% 129,600 full-grid members when nine shift pairs are included.
% Spinach LBFGS replaces SIMPSON CG-GRAPE; see alanine_mas.m for the
% shared model, sampling, normalisation, and initial-waveform differences.
% Both traces use the same fixed, on-resonance half-outer-layer monitor.
%
%   result=alanine_64p()
%
% result contains both input waveforms in Hz, wall-clock traces, and
% full-grid final scores; see alanine_compare.m.
% Only the first 80 min of HADES were run on 64 workers: 1230 of
% 3000 iterations, with best monitor transfer 18.1% (about 3.9 s per
% iteration). No completed comparison or final full-grid score was obtained.
%
% Powder and RF quadratures: see data/README.md.
%
% talos@spindynamics.org

function result=alanine_64p()

% Fit on 64 process workers with iteration limits of 3000 (HADES) and 50 (LBFGS)
result=alanine_compare('0p7a_64p',{0,0},[3000 50],64);

end


