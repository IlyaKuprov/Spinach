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
% Neither fit converged on 64 workers. HADES used its 3000 iterations
% (68.8 min, 18446 objective calls); LBFGS used its 100 iterations
% (3.55 h, 108 gradient calls). Final monitor/full transfers were
% 41.5%/43.5% and 48.9%/53.9%, respectively. Monitor transfer reached
% 30% at 1750 s and 1743 s; at one hour it was 40.8% and 44.8%.
% The paper reports HADES 54.6% and CG-GRAPE 56.0% after about 11 h
% on 16 cores. These capped Spinach fits do not reproduce those endpoints.
%
% Calculation time: 4 h 44 min on 64 workers, including setup and rescoring.
%
% talos@spindynamics.org

function result=alanine_8p()

% Fit on 64 process workers with iteration limits of 3000 (HADES) and 100 (LBFGS)
result=alanine_compare('0p7u_8p',{0,0},[3000 100],64);

end


