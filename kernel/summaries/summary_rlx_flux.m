% Point-to-point magnetisation flux reporting. Syntax:
%
%                    summary_rlx_flux(spin_system)
%
% Parameters:
%
%    spin_system - Spinach data structure with compiled flux records
%
% Outputs:
%
%    This function prints flux rates to the configured output stream.
%
% i.kuprov@soton.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=summary_rlx_flux.m>

function summary_rlx_flux(spin_system)

% Check consistency
grumble(spin_system);

% Report flux inputs before basis construction
if ismember('flux',spin_system.rlx.theories)&&(~isempty(spin_system.rlx.flux_rate))

    % Report the effect of transport on correlations
    switch spin_system.rlx.flux_type
        case 'intramolecular'
            report(spin_system,'intramolecular magnetisation flux, correlations will be kept.');
        case 'intermolecular'
            report(spin_system,'intermolecular magnetisation flux, correlations will be damped.');
    end

    % Tabulate the directed transfer rates in hertz
    flux=spin_system.rlx.flux_rate;
    report(spin_system,'point-to-point flux rates:');
    report(spin_system,'===============================');
    report(spin_system,' N(from)   N(to)    Rate(Hz)   ');
    report(spin_system,'-------------------------------');
    for n=1:size(flux,1)
        report(spin_system,sprintf(' %-3d      %-3d      %+0.3e',flux{n,:}));
    end

end

end

% Consistency enforcement
function grumble(spin_system)
if ~isstruct(spin_system)
    error('spin_system must be a structure.');
end
end

