% Lorentz algebra generators in (L,0) plus (0,L). Syntax:
%
%                    [J,K,Kil]=lorentz(L)
%
% Parameters:
%
%     L    -   integer or half-integer rank, L>=1/2
%
% Outputs:
%
%     J    -   three rotation generators
%
%     K    -   three boost generators
%
%     Kil  -   Killing form (expensive)
%
% The generators preserve both blocks and exponentiate to a
% representation of SL(2,C), the double cover of the proper
% orthochronous Lorentz group. Only integer L gives a single-valued
% representation of that group. Adjoining spatial parity, which
% exchanges the blocks, makes the representation irreducible.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=lorentz.m>

function [J,K,Kil]=lorentz(L)

% Check consistency
grumble(L);

% Dimension and Pauli blocks
D=2*L+1; s=pauli(D);

% Rotation and boost generators
J.x=full([s.x zeros(D,D); zeros(D,D) s.x]);
J.y=full([s.y zeros(D,D); zeros(D,D) s.y]);
J.z=full([s.z zeros(D,D); zeros(D,D) s.z]);
K.x=full([1i*s.x zeros(D,D); zeros(D,D) -1i*s.x]);
K.y=full([1i*s.y zeros(D,D); zeros(D,D) -1i*s.y]);
K.z=full([1i*s.z zeros(D,D); zeros(D,D) -1i*s.z]);

% Collect generators
gens={J.x J.y J.z K.x K.y K.z};

% Killing form is expensive
if nargout>2
    
    % Preallocate Killing form
    Kil=zeros(numel(gens),numel(gens),'like',1i);
    
    % Loop over generators
    for n=1:numel(gens)
        
        % Get the first operator adjoint
        AdA=kron(eye(2*D,2*D),gens{n})-kron(transpose(gens{n}),eye(2*D,2*D));
        
        % Loop over generators
        for k=1:numel(gens)
            
            % Get the second operator adjoint
            AdB=kron(eye(2*D,2*D),gens{k})-kron(transpose(gens{k}),eye(2*D,2*D));
            
            % Get the Killing form element
            Kil(n,k)=trace(AdA*AdB);
            
        end
        
    end
    
end
    
end

% Consistency enforcement
function grumble(L)
if (~isnumeric(L))||(~isscalar(L))||(~isreal(L))||...
   (mod(2*L,1)~=0)||(L<0.5)
    error('L must be a positive integer or half-integer.');
end
end

% The FBI is the only organization on Earth complaining
% that computer security is too good.
%
% Matt Blaze

