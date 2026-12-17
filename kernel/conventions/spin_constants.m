% Fundamental constants in SI units for specifying a Spinach system
% before create(). Syntax:
%
%                        constants=spin_constants()
%
% Output: hbar (J s), kbol (J/K), freeg (dimensionless), mu0 (N/A^2),
% and muB (J/T). After construction these values live in spin_system.tols.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=spin_constants.m>

function constants=spin_constants()

% Exact SI definitions and CODATA 2022 values
constants.hbar=6.62607015e-34/(2*pi); % J*s, exact number
constants.kbol=1.380649e-23; % J*K^{-1}, exact number
constants.freeg=2.00231930436092; % CODATA 2022
constants.mu0=1.25663706127e-6; % N A^{-2}, CODATA 2022
constants.muB=9.2740100657e-24; % J T^-1, CODATA 2022

end

