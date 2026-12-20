% Automated relaxation theory analysis. Prints longitudinal
% and transverse relaxation rates and times for all spins in
% the system. Syntax:
%
%     [r1,r2,t1,t2,R]=relaxan(spin_system,euler_angles)
%
% Parameters:
%
%      euler_angles - optional euler angles for situations
%                     when relaxation properties are orien-
%                     tation-dependent
%
% Outputs:
%
%      r1 - initial longitudinal self-decay rates in s^-1,
%           one entry per spin in a column vector
%
%      r2 - initial transverse self-decay rates in s^-1,
%           one entry per spin in a column vector
%
%      t1 - element-wise reciprocals of r1, in seconds
%
%      t2 - element-wise reciprocals of r2, in seconds
%
%       R - relaxation superoperator returned by relaxation(),
%           with dynamic frequency shifts governed by inter.rlx_dfs
%           ('ignore' by default, or 'keep')
%
% Note: rates use only the real part of the normalised projection
%       of R onto Lz or L+. With cross-relaxation, the reciprocal
%       rates need not be single-exponential decay times.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=relaxan.m>

function [r1,r2,t1,t2,R]=relaxan(spin_system,euler_angles)

% Move into adjoint representation if needed
spin_system=sim2liouv(spin_system,struct(),[],[],[]);

% Check consistency
if nargin==2
    grumble(spin_system,euler_angles);
else
    grumble(spin_system);
end

% Compute the relaxation superoperator
if nargin==2
    R=relaxation(spin_system,euler_angles);
else
    R=relaxation(spin_system);
end

% Preallocate outputs
r1=zeros(spin_system.comp.nspins,1);
r2=zeros(spin_system.comp.nspins,1);
t1=zeros(spin_system.comp.nspins,1);
t2=zeros(spin_system.comp.nspins,1);

% Fill the arrays
parfor n=1:spin_system.comp.nspins

    % Longitudinal relaxation
    Lz=coil_state(spin_system,{'Lz'},{n});
    r1(n)=-real((Lz'*R*Lz)/(Lz'*Lz)); t1(n)=1/r1(n);

    % Transverse relaxation
    Lp=coil_state(spin_system,{'L+'},{n});
    r2(n)=-real((Lp'*R*Lp)/(Lp'*Lp)); t2(n)=1/r2(n);

end

% Do the printing
report(spin_system,'===============================================================');
report(spin_system,' Number  Isotope  R1(Hz)      R2(Hz)      T1(s)       T2(s)    ');
report(spin_system,'===============================================================');
for n=1:spin_system.comp.nspins
    report(spin_system,[' ' pad(num2str(n),8) pad(spin_system.comp.isotopes{n},9)...
                        pad(num2str(r1(n),'%4.3e'),12) pad(num2str(r2(n),'%4.3e'),12)...
                        pad(num2str(t1(n),'%4.3e'),12) pad(num2str(t2(n),'%4.3e'),12)...
                        spin_system.comp.labels{n}]);
end
report(spin_system,'===============================================================');

end

% Consistency enforcement
function grumble(spin_system,euler_angles)
if ~ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv'})
    error('this function is only available in Liouville space.');
end
if (nargin>1)&&(~isempty(euler_angles))&&...
   ((~isnumeric(euler_angles))||(~isreal(euler_angles))||(numel(euler_angles)~=3))
    error('euler_angles must be a three-element real vector.');
end
end

% By the grace of reality and the nature of life, man - every man - is an
% end in himself, he exists for his own sake, and the achievement of his
% own happiness is his highest moral purpose.
%
% Ayn Rand, "Atlas Shrugged"

