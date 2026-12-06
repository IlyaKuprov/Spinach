% Compares two pulse optimisers across proton and carbon chemical shifts.
% Figure 3 (bottom) of Lindale, Sarkar, and Reif, arXiv:2612.01801v1:
% 129,600 full-grid members and 800 per HADES objective (Table 1).
% Spinach LBFGS replaces SIMPSON CG-GRAPE; see alanine_mas.m for the
% shared model, sampling, normalisation, and initial-waveform differences.
% Both traces use the same fixed, on-resonance half-outer-layer monitor.
%
%   result=alanine_64p_cs()
%
% result contains both input waveforms in Hz, wall-clock traces, and
% full-grid final scores; see alanine_compare.m.
% The full-size fit was not run: only reduced checks and individual
% objective calls in the underlying model were tested.
%
% Powder and RF quadratures: see data/README.md.
%
% talos@spindynamics.org

function result=alanine_64p_cs()

% Fit on 64 process workers with iteration limits of 3000 (HADES) and 8 (LBFGS)
result=alanine_compare('0p7a_64p',{[-1 0 1],[-7.5 0 7.5]},[3000 8],64);

end


