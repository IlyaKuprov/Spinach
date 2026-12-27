% Constructs one Lindblad jump between substance blocks. Syntax:
%
%                K=jump_gen(spin_system,substances,jump)
%
% Parameters:
%
%    spin_system - Spinach system with a zeeman-liouv basis
%
%    substances  - real double row of two substance indices
%                  [source target], numbered from one
%
%    jump        - finite double matrix in the local Zeeman bases,
%                  target Hilbert dimension by source Hilbert
%                  dimension, in inverse square roots of seconds
%
% Outputs:
%
%    K           - sparse direct-sum derivative generator in inverse
%                  seconds, square on the compiled Liouville space
%
% Note: include the square root of the rate in the jump. Sum the
%       generators of independent channels and use H+1i*K in step().
%       Equal indices give a dissipator within one substance.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=jump_gen.m>

function K=jump_gen(spin_system,substances,jump)

% Check consistency
grumble(spin_system,substances,jump);

% Locate the vectorised density matrices in the direct sum
offsets=spin_system.bas.offsets;
source=(offsets(substances(1))+1):offsets(substances(1)+1);
target=(offsets(substances(2))+1):offsets(substances(2)+1);

% Transfer the selected state into the product block
jump=sparse(jump);
K=mprealloc(spin_system,0);
K(target,source)=kron(conj(jump),jump);

% Subtract the source loss even when the two blocks coincide
K(source,source)=K(source,source)-hilb2liouv(jump'*jump,'acomm')/2;

end

% Consistency enforcement
function grumble(spin_system,substances,jump)
if ~strcmp(spin_system.bas.formalism,'zeeman-liouv')
    error('Spinach:jump_gen:formalism','jump generators require zeeman-liouv formalism.');
end
if ~isa(substances,'double')||~isreal(substances)||~isequal(size(substances),[1 2])||...
   ~all(ismember(substances,1:spin_system.bas.nsubst))
    error('Spinach:jump_gen:substances','substances must be a double row of two valid substance indices.');
end
if ~isa(jump,'double')||~ismatrix(jump)||any(~isfinite(nonzeros(jump)))
    error('Spinach:jump_gen:matrix','jump must be a finite double matrix.');
end
if size(jump,1)^2~=spin_system.bas.nstates(substances(2))||...
   size(jump,2)^2~=spin_system.bas.nstates(substances(1))
    error('Spinach:jump_gen:dimensions','jump must map the source Hilbert space into the target Hilbert space.');
end
end

