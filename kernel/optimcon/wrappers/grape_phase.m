% Cost function for optimal control using the GRAPE algorithm. Returns
% fidelity, gradient, and Hessian for a given waveform, specified in po-
% lar coordinates. Only the phase channel gradient is returned, the am-
% plitude profile is taken as a given. Syntax:
%
%   [traj_data,fidelity,gradient,hessian]=grape_phase(phi_profile,spin_system)
%
% Parameters:
%
%   phi_profile   - set of control pulse phases from an amplitude-phase
%                   description.
%
%   spin_system   - output of optimcon() with fixed time-domain amplitudes
%                   and an empty control.basis; use grape_xy() for
%                   Cartesian basis coefficients.
%
% Outputs:
%
%   fidelity      - figure of merit for the overlap of the current state
%                   of the system and the desired state(s). When penalty
%                   methods are specified, fidelity is returned as an ar-
%                   ray separating the penalties from the simulation
%                   fidelity.
%
%   gradient      - gradient of the fidelity with respect to the control
%                   sequence. When penalty methods are specified, gradi-
%                   ent is returned as an array separating penalty gra-
%                   dients from the fidelity gradient.
%
%   hessian       - Hessian of the fidelity with respect to the control
%                   sequence. When penalty methods are specified, gradi-
%                   ent is returned as an array separating penalty Hes-
%                   sians from the fidelity Hessian.
%
% david.goodwin@inano.au.dk
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=grape_phase.m>

function [traj_data,fidelity,gradient,hessian]=grape_phase(phi_profile,spin_system)

% Check consistency
grumble(spin_system,phi_profile);

% Extract the amplitude profile
amplitudes=spin_system.control.amplitudes;

% Count penalty terms
npenterms=numel(spin_system.control.penalties);

% Transform into Cartesian coordinates
waveform_xy=zeros(2*size(phi_profile,1),size(phi_profile,2));
for n=1:size(phi_profile,1)
    [waveform_xy(2*n-1,:),waveform_xy(2*n,:)]=polar2cartesian(amplitudes(n,:),phi_profile(n,:));
end

% Translate the freeze mask to Cartesians
spin_system.control.freeze=logical(kron(spin_system.control.freeze,[1; 1]));

% Just fidelity
if nargout==2

    % Call Cartesian GRAPE
    [traj_data,fidelity]=grape_xy(waveform_xy,spin_system);

elseif nargout==3

    % Call Cartesian GRAPE for fidelity and gradient
    [traj_data,fidelity,grad_xy]=grape_xy(waveform_xy,spin_system);

    % Preallocate the answer
    gradient=zeros(size(phi_profile,1),size(phi_profile,2),npenterms+1);

    % Loop over phase tracks
    for n=1:size(phi_profile,1)

        % Loop over penalites
        for k=1:(npenterms+1)

            % Translate derivatives
            [~,~,~,gradient(n,:,k)]=cartesian2polar(waveform_xy(2*n-1,:),waveform_xy(2*n,:),...
                                                    grad_xy(2*n-1,:,k),  grad_xy(2*n,:,k));

        end

    end

elseif nargout==4

    % Call Cartesian ensemble GRAPE for fidelity, gradient, and Hessian
    [traj_data,fidelity,grad_xy,hess_xy]=grape_xy(waveform_xy,spin_system);

    % Preallocate the answer
    gradient=zeros(size(phi_profile,1),size(phi_profile,2),npenterms+1);
    hessian=zeros(numel(phi_profile),numel(phi_profile),npenterms+1);

    % Loop over phase tracks
    for n=1:size(phi_profile,1)

        % Loop over penalites
        for k=1:(npenterms+1)

            % Translate derivatives
            [~,~,~,gradient(n,:,k)]=cartesian2polar(waveform_xy(2*n-1,:),waveform_xy(2*n,:),...
                                                    grad_xy(2*n-1,:,k),  grad_xy(2*n,:,k));

        end

    end

    % Transform Hessian from n^2 kxk block matrices to k^2 nxn matrices
    for n=1:size(hess_xy,3)
        hess_xy(:,:,n)=hess_reorder(hess_xy(:,:,n),spin_system.control.ncontrols,...
                                                   spin_system.control.pulse_nsteps);
    end

    % Loop over phase tracks
    for n=1:size(phi_profile,1)

        % Pair the row channel with each column channel
        for k=1:size(phi_profile,1)

            % Row-side waveform
            row_x=waveform_xy(2*n-1,:);
            row_y=waveform_xy(2*n,:);

            % Column-side waveform
            col_x=waveform_xy(2*k-1,:);
            col_y=waveform_xy(2*k,:);

            % Loop over penalties
            for m=1:(npenterms+1)

                % Gradients
                Dx=grad_xy(2*n-1,:,m);
                Dy=grad_xy(2*n,:,m);

                % Hessian blocks
                hess_block=hess_xy(1+2*spin_system.control.pulse_nsteps*(n-1):2*spin_system.control.pulse_nsteps*(n),...
                                   1+2*spin_system.control.pulse_nsteps*(k-1):2*spin_system.control.pulse_nsteps*(k),m);
                Dxx=hess_block(1:end/2,1:end/2);     Dxy=hess_block(1:end/2,1+end/2:end);
                Dyx=hess_block(1+end/2:end,1:end/2); Dyy=hess_block(1+end/2:end,1+end/2:end);

                % Translate second derivatives
                Dpp=(row_y'*col_y).*Dxx+(row_x'*col_x).*Dyy...
                   -(row_x'*col_y).*Dyx-(row_y'*col_x).*Dxy;
                if n==k
                    Dpp=Dpp-diag(row_x.*Dx)-diag(row_y.*Dy);
                end

                % Make the phase Hessian
                hessian(1+spin_system.control.pulse_nsteps*(n-1):spin_system.control.pulse_nsteps*(n),...
                        1+spin_system.control.pulse_nsteps*(k-1):spin_system.control.pulse_nsteps*(k),m)=Dpp;

            end

        end

    end

    % Match the Hessian ordering to Matlab vectorisation
    for n=1:(npenterms+1)
        hessian(:,:,n)=hess_reorder(hessian(:,:,n),spin_system.control.pulse_nsteps,...
                                                   size(phi_profile,1));
    end

end

end

% Consistency enforcement
function grumble(spin_system,phi_profile)
if ~isfield(spin_system,'control')
    error('control data missing from spin_system, run optimcon() first.');
end
if ~isempty(spin_system.control.basis)
    error('grape_phase requires an empty control.basis; use grape_xy for basis coefficients.');
end
if ~isfield(spin_system.control,'amplitudes')
    error('control amplitude profile missing from spin_system.control.amplitudes.');
end
amp_profile=spin_system.control.amplitudes;
if mod(spin_system.control.ncontrols,2)~=0
    error('phase-amplitude optimisations must have an even number of controls.');
end
if (~isnumeric(amp_profile))||(~isreal(amp_profile))
    error('amp_profile must be an array of real numbers.');
end
if any(amp_profile(:)<0)
    error('all elements of amp_profile must be non-negative.');
end
if (~isnumeric(phi_profile))||(~isreal(phi_profile))
    error('phi_profile must be an array of real numbers');
end
if numel(amp_profile)~=numel(phi_profile)
    error('amp_profile and phi_profile must have the same number of elements.');
end
if size(amp_profile,1)~=spin_system.control.ncontrols/2
    error('the number of rows in amp_profile must be half the number of controls.');
end
if size(phi_profile,1)~=spin_system.control.ncontrols/2
    error('the number of rows in phi_profile must be half the number of controls.');
end
switch spin_system.control.integrator
    case 'rectangle'
        if size(amp_profile,2)~=spin_system.control.pulse_nsteps
            error('the number of columns in amp_profile must be equal to the number of time steps.');
        end
        if size(phi_profile,2)~=spin_system.control.pulse_nsteps
            error('the number of columns in phi_profile must be equal to the number of time steps.');
        end
    case 'trapezium'
        if size(amp_profile,2)~=(spin_system.control.pulse_nsteps+1)
            error('the number of columns in amp_profile must be (number of time steps)+1.');
        end
        if size(phi_profile,2)~=(spin_system.control.pulse_nsteps+1)
            error('the number of columns in phi_profile must be (number of time steps)+1.');
        end
    otherwise
        error('unknown time propagation algorithm.');
end
end

% Perfection (in design) is achieved not when there is nothing
% more to add, but rather when there is nothing more to take away.
%
% Antoine de Saint-Exupery

