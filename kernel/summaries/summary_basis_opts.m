% Prints basis-set option summary for a Spinach system. Syntax:
%
%                 summary_basis_opts(spin_system)
%
% Parameters:
%
%    spin_system  - Spinach spin system description object
%
% Outputs:
%
%    this function prints to the console or to the user-specified
%    output via report.m function
%
% Note: IK-1 coupling groups and
%       IK-1 and IK-2 proximity groups need only be connected.
%       The distance cut-off applies to edges, not all pairs.
%       Spin pairs require abs(trace(J)/3) for scalar_couplings
%       or norm(J,2) otherwise (always for IK-DNP) to exceed
%       inter_cutoff strictly, with J and the cut-off in Hz.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=summary_basis_opts.m>

function summary_basis_opts(spin_system)

% Check consistency
grumble(spin_system);

% Report the formalism
switch spin_system.bas.formalism
    case 'zeeman-wavef'
        report(spin_system,'Zeeman basis set using wavefunction formalism.');
    case 'zeeman-hilb'
        report(spin_system,'Zeeman basis set using Hilbert space matrix formalism.');
    case 'zeeman-liouv'
        report(spin_system,'Zeeman basis set using Liouville space matrix formalism.');
    case 'sphten-liouv'
        report(spin_system,'spherical tensor basis set using Liouville space matrix formalism.');
    otherwise
        error('unrecognized formalism - see the basis preparation section of the manual.');
end

% Report the approximation
if strcmp(spin_system.bas.formalism,'sphten-liouv')

    % Select the appropriate correlation limits
    switch spin_system.bas.approximation

        case 'IK-0'

            % Report the order limit within each substance
            report(spin_system,['IK-0 approximation - all correlations of all spins up to order ' int2str(spin_system.bas.inter_level)...
                                ' within each chemical substance.']);

        case 'IK-1'

            % Report coupling and proximity cut-offs
            report(spin_system,['IK-1 approximation - connected groups of up to ' int2str(spin_system.bas.inter_level)...
                                ' spins on the coupling graph.']);
            report(spin_system,['IK-1 approximation - connected groups of up to ' int2str(spin_system.bas.prox_level)...
                                ' spins on the proximity graph, edge length < ' num2str(spin_system.tols.prox_cutoff) ' Angstrom.']);
            report(spin_system,['IK-1 approximation - spin-pair edges from ' strrep(spin_system.bas.connectivity,'_',' ') ...
                                ': measure > ' num2str(spin_system.tols.inter_cutoff)...
                                ' Hz (scalar: abs(trace(J)/3), full: norm(J,2)).']);

        case 'IK-2'

            % Report nearest neighbours and the proximity cut-off
            report(spin_system, 'IK-2 approximation - spin correlations involving all nearest neighbours of each spin on the coupling graph.');
            report(spin_system,['IK-2 approximation - connected groups of up to ' int2str(spin_system.bas.prox_level)...
                                ' spins on the proximity graph, edge length < ' num2str(spin_system.tols.prox_cutoff) ' Angstrom.']);
            report(spin_system,['IK-2 approximation - spin-pair edges from ' strrep(spin_system.bas.connectivity,'_',' ') ...
                                ': measure > ' num2str(spin_system.tols.inter_cutoff)...
                                ' Hz (scalar: abs(trace(J)/3), full: norm(J,2)).']);

        case 'IK-DNP'

            % Distinguish electron, nuclear, and mixed correlations
            report(spin_system,['IK-DNP approximation | Max inter-electron correlation level:   ' int2str(spin_system.bas.inter_level(1))]);
            report(spin_system,['IK-DNP approximation | max electron-nuclear correlation level: ' int2str(spin_system.bas.inter_level(2))]);
            report(spin_system,['IK-DNP approximation | max inter-nuclear correlation level:    ' int2str(spin_system.bas.inter_level(3))]);
            report(spin_system, 'IK-DNP approximation | with nearest neighbours on the coupling graph.');
            report(spin_system,['IK-DNP approximation | spin-pair edges require norm(J,2) > ' num2str(spin_system.tols.inter_cutoff) ' Hz.']);

        case 'IK-SBS'

            % Distinguish boson, spin, and mixed correlations
            report(spin_system,['IK-SBS approximation | max boson-boson correlation level: ' int2str(spin_system.bas.inter_level(1))]);
            report(spin_system,['IK-SBS approximation | max spin-boson correlation level:  ' int2str(spin_system.bas.inter_level(2))]);
            report(spin_system,['IK-SBS approximation | max spin-spin correlation level:   ' int2str(spin_system.bas.inter_level(3))]);
            report(spin_system,['IK-SBS approximation | spin-pair edges from ' strrep(spin_system.bas.connectivity,'_',' ') ...
                                ': measure > ' num2str(spin_system.tols.inter_cutoff)...
                                ' Hz (scalar: abs(trace(J)/3), full: norm(J,2)).']);

        case 'none'

            % Announce the complete basis
            report(spin_system, 'starting with complete basis set on all spins...');

        otherwise

            % Reject an unknown basis approximation
            error('unrecognized approximation level - see the basis set preparation manual.');

    end

end

end

% Consistency enforcement
function grumble(spin_system)
if ~isstruct(spin_system)
    error('spin_system must be a structure.');
end
end

% According to a trade legend, Uhlenbeck and Goudsmit (students of
% Ehrenfest when they stumbled upon the concept of spin) presented
% it to Ehrenfest and said, in effect "here's our theory, but don't
% publish it - it can't be right". He submitted it anyway with the
% justification that they were "young enough to be able to afford
% a stupidity".

