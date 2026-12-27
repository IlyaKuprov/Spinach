% Carr-Purcell or CPMG echo train with detection. Syntax:
%
%          fid=cpmg(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    spin_system           - Spinach data structure
%
%    parameters.rho0       - initial state column vector
%
%    parameters.coil       - detection state column vector
%
%    parameters.pulse_op   - spin-space pi/2 excitation generator
%
%    parameters.refocus_op - spin-space pi pulse generator of the same
%                            size, orthogonal in phase for CPMG (e.g.
%                            Lx excitation and Ly refocusing); omit to
%                            reuse pulse_op for Carr-Purcell
%
%    parameters.spc_dim    - spatial dimension, 1 for a single point
%
%    parameters.nloops     - positive integer number of echoes
%
%    parameters.timestep   - positive time step, seconds
%
%    parameters.npoints    - positive integer steps per half-echo
%
%    H                     - Hamiltonian superoperator, rad/s
%
%    R                     - relaxation superoperator, 1/s
%
%    K                     - kinetics superoperator, 1/s
%
% Outputs:
%
%    fid - row vector of (2*nloops+1)*npoints samples starting at
%          zero time, one per timestep, after any pulse at that time
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=cpmg.m>

function fid=cpmg(spin_system,parameters,H,R,K)

% Check consistency
grumble(spin_system,parameters,H,R,K);

% Lift both pulse generators over space, reusing the first for Carr-Purcell
space=speye(parameters.spc_dim);
excitation=kron(space,parameters.pulse_op);
if isfield(parameters,'refocus_op')
    refocusing=kron(space,parameters.refocus_op);
else
    refocusing=excitation;
end

% Compose Liouvillian
L=H+1i*R+1i*K;

% Excitation pulse
rho=step(spin_system,excitation,parameters.rho0,pi/2);

% Propagate to the first refocusing pulse
npts=parameters.npoints;
traj=evolution(spin_system,L,[],rho,parameters.timestep,npts,'trajectory');

% Reserve the endpoint for the pulse and record the preceding samples
fid=zeros(1,(2*parameters.nloops+1)*npts);
fid(1:npts)=parameters.coil'*traj(:,1:end-1);

% CPMG loop
for n=1:parameters.nloops

    % Refocus at the endpoint of the preceding interval
    rho=step(spin_system,refocusing,traj(:,end),pi);

    % Propagate to the next pulse time
    traj=evolution(spin_system,L,[],rho,parameters.timestep,2*npts,'trajectory');

    % Record the echo starting immediately after the pulse
    idx=(2*n-1)*npts+(1:2*npts);
    fid(idx)=parameters.coil'*traj(:,1:end-1);

end

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K) %#ok<INUSL>
if (~isnumeric(H))||(~isnumeric(R))||(~isnumeric(K))||(~ismatrix(H))||(~ismatrix(R))||(~ismatrix(K))
    error('H, R and K arguments must be matrices.');
end
if (~all(size(H)==size(R)))||(~all(size(R)==size(K)))
    error('H, R and K matrices must have the same dimension.');
end
if ~isfield(parameters,'nloops')
    error('number of CPMG loops should be specified in parameters.nloops variable.');
end
if (~isnumeric(parameters.nloops))||(numel(parameters.nloops)~=1)||...
   (~isreal(parameters.nloops))||(parameters.nloops<1)||(mod(parameters.nloops,1)~=0)
    error('parameters.nloops should be a positive integer.');
end
if ~isfield(parameters,'timestep')
    error('time step should be specified in parameters.timestep variable.');
end
if (~isnumeric(parameters.timestep))||(numel(parameters.timestep)~=1)||...
   (~isreal(parameters.timestep))||(parameters.timestep<=0)
    error('parameters.timestep should be a positive real number.');
end
if ~isfield(parameters,'npoints')
    error('number of points should be specified in parameters.npoints variable.');
end
if (~isnumeric(parameters.npoints))||(numel(parameters.npoints)~=1)||...
   (~isreal(parameters.npoints))||(parameters.npoints<1)||(mod(parameters.npoints,1)~=0)
    error('parameters.npoints should be a positive integer.');
end
if ~isfield(parameters,'rho0')
    error('initial state must be specified in parameters.rho0 variable.');
end
if ~isfield(parameters,'coil')
    error('detection state must be specified in parameters.coil variable.');
end
if ~isfield(parameters,'pulse_op')
    error('pulse operator must be specified in parameters.pulse_op variable.');
end
if isfield(parameters,'refocus_op')&&...
   ((~isnumeric(parameters.refocus_op))||(~ismatrix(parameters.refocus_op))||...
    (~isequal(size(parameters.refocus_op),size(parameters.pulse_op)))||...
    (~all(isfinite(parameters.refocus_op),'all')))
    error('parameters.refocus_op must be a finite numeric matrix the size of parameters.pulse_op.');
end
end

% "Listen, man-cub," said the Bear, and his voice rumbled like thunder on a hot 
% night. "I have taught thee all the Law of the Jungle for all the peoples of 
% the jungle - except the Monkey-Folk who live in the trees. They have no law. 
% They are outcasts. They have no speech of their own, but use the stolen words 
% which they overhear when they listen, and peep, and wait up above in the bran-
% ches. Their way is not our way. They are without leaders. They have no remem-
% brance. They boast and chatter and pretend that they are a great people about
% to do great affairs in the Jungle, but the falling of a nut turns their minds
% to laughter and all is forgotten [...] and they desire, if they have any fixed
% desire, to be noticed by the Jungle People. But we do not notice them even
% when they throw nuts and filth on our heads."
%
% Rudyard Kiling, "The Jungle Book"

