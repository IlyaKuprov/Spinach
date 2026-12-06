% Compares two pulse optimisers on the conventional eight-point coil.
% Figure 3 (top) of Lindale, Sarkar, and Reif, arXiv:2612.01801v1:
% 1,800 full-grid members and 200 per HADES objective. Table 1 lists
% 16,200 full-grid members when nine shift pairs are included.
% Spinach LBFGS replaces SIMPSON CG-GRAPE; see alanine_mas.m for the
% shared model, sampling, normalisation, and initial-waveform differences.
% Both traces use the same fixed, on-resonance half-outer-layer monitor.
%
%   result=alanine_8p()
%
% result contains both input waveforms in Hz, wall-clock traces, and
% full-grid final scores; see alanine_compare.m.
% Powder and RF quadratures: see data/README.md.
%
% talos@spindynamics.org

function result=alanine_8p()

% Fit on 64 process workers with iteration limits of 3000 (HADES) and 100 (LBFGS)
result=alanine_compare('0p7u_8p',{0,0},[3000 100],64);

end


