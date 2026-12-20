% Approximate spin locking by projecting onto the diagonal in a frame
% where the lock axis lies along Z. Magnetisation along the lock axis
% and products of such components survive. Syntax:
%
%               rho=spinlock(spin_system,Lx,Ly,rho,direction)
%
% Parameters:
%
%      Lx         - X magnetisation operator on the spins that
%                   should be locked
%
%      Ly         - Y magnetisation operator on the spins that
%                   should be locked
%
%      rho        - state vector or a bookshelf stack thereof
%
%      direction  - direction in which the spins should be lo-
%                   cked, 'X' or 'Y'.
%
% Outputs:
%
%      rho        - state vector or a bookshelf stack thereof
%
% Note: this is an approximation to what happens during a real spin locking
%       process. If you need a very accurate simulation, you would need to
%       model the spin locking explicitly by adding RF terms to the system
%       Hamiltonian.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=spinlock.m>

function rho=spinlock(spin_system,Lx,Ly,rho,direction)

% Check consistency
grumble(Lx,Ly,rho,direction);

% Decide the direction
switch direction
    
    case 'X'
        
        % Retain diagonal order in the X lock frame
        rho=step(spin_system,Ly,rho,pi/2);
        rho=homospoil(spin_system,rho,'destroy');
        rho=step(spin_system,Ly,rho,-pi/2);
        
    case 'Y'

        % Retain diagonal order in the Y lock frame
        rho=step(spin_system,Lx,rho,pi/2);
        rho=homospoil(spin_system,rho,'destroy');
        rho=step(spin_system,Lx,rho,-pi/2);
        
    otherwise
        
        % Complain and bomb out
        error('unrecognized spin locking direction.');
        
end

end

% Consistency enforcement
function grumble(Lx,Ly,rho,direction)
if (~ischar(direction))||(~ismember(direction,{'X','Y'}))
    error('direction argument can be ''X'' or ''Y''');
end
if (~isnumeric(Lx))||(size(Lx,1)~=size(Lx,2))||(~ishermitian(Lx))||...
   (~isnumeric(Ly))||(size(Ly,1)~=size(Ly,2))||(~ishermitian(Ly))
    error('Lx and Ly must be Hermitian square matrices');
end
if ~all(size(Lx)==size(Ly))
    error('Lx and Ly must have the same dimension.');
end
if (~isnumeric(rho))||(size(rho,1)~=size(Lx,1))
    error('rho must have the same number of rows as Lx and Ly.');
end
end

% To every dog - his bone and cage,
% To every wolf - his teeth and rage.
%
% Victor Tsoy

