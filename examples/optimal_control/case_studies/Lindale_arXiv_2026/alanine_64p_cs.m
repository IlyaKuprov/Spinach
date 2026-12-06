% Compares two pulse optimisers across proton and carbon chemical shifts.
% Figure 3 (bottom) of Lindale, Sarkar, and Reif, arXiv:2612.01801v1:
% 129,600 full-grid members and 800 per HADES objective (Table 1).
% Uses three phase-locked rotor angles and Table 1 training populations
% (8/32 elements), rather than the reference code's 16-core rule (16/32).
% Spinach LBFGS replaces SIMPSON CG-GRAPE; the native proton flip-flop
% coupling and the smooth RF bounds differ from the deposited model.
% GRAPE uses two nodes per step, not the reference three-node rule.
% Both traces use the same fixed, on-resonance half-outer-layer monitor.
%
%   result=alanine_64p_cs()
%
% result contains both input waveforms in Hz, wall-clock traces, and
% full-grid final scores; see alanine_compare.m and data/README.md.
%
% Powder and RF tables: https://github.com/jacoblindale-dotcom/SPIN_FORGE
% at a119534; data/README.md lists the original filenames.
%
% talos@spindynamics.org

function result=alanine_64p_cs()

% Fit the same initial waveform with HADES and LBFGS on 64 process workers
result=alanine_compare('0p7a_64p',{[-1 0 1],[-7.5 0 7.5]},[3000 20],64);

end


