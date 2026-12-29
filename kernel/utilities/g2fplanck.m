% Returns gradient operators within the Fokker-Planck formalism
% used in the imaging module of Spinach. Syntax:
%
%                G=g2fplanck(spin_system,parameters)
%
% Parameters:
%
%   spin_system             - Spinach spin system description object
%
%   parameters.dims         - a vector with one, two or three
%                             elements giving the dimensions
%                             of the box, metres
%
%   parameters.npts         - a vector with one, two or three
%                             elements giving number of points
%                             in each dimension of the box
%
%   parameters.cell_centres - logical scalar, true for voxel centres,
%                             false (default) for box endpoints
%
% Outputs:
%
%   G - a cell array with the three gradient operators 
%       ordered as {Gx,Gy,Gz}, normalised to 1 T/m, empty
%       matrices for non-existent dimensions
%
% Note: gradients are assumed to be linear and centred on the
%       middle of the sample.
%
% Note: the direct product order is Z(x)Y(x)X(x)Spin, this cor-
%       responds to a column-wise vectorisation of a 3D array
%       with dimensions ordered as [X Y Z].
%
% Note: polyadic objects are returned, use inflate() to get the
%       corresponding sparse matrix.
%
% a.j.allami@soton.ac.uk
% ilya.kuprov@weizmann.ac.il
% mariagrazia.concilio@sjtu.edu.cn
%
% <https://spindynamics.org/wiki/index.php?title=g2fplanck.m>

function G=g2fplanck(spin_system,parameters)

% Check consistency
grumble(spin_system,parameters);

% Call Spinach to build magnet Zeeman Hamiltonian (per Tesla)
H=hamiltonian(assume(spin_system,'labframe','zeeman'))/spin_system.inter.magnet;

% Empty arrays as default
Gx=[]; Gy=[]; Gz=[]; %#ok<NASGU>

% Place the origin halfway across each box dimension
coords=cell(1,numel(parameters.npts));
units=cell(1,numel(parameters.npts));
for k=1:numel(parameters.npts)

    % Measure the half-width from the two box boundaries
    radius=mean([0 parameters.dims(k)]);
    grid=linspace(-1,1,parameters.npts(k));
    n=numel(grid);

    % Move each extreme inwards by half a voxel before rotation
    if isfield(parameters,'cell_centres')&&parameters.cell_centres
        radius=radius*((n-1)/n);
    end

    % Match the identity factors to the actual grid lengths
    coords{k}=spdiags(radius*grid',0,n,n);
    units{k}=opium(n,1);

end

% Build gradient operators
switch numel(parameters.npts)

    case 1

        % Generate normalised gradient operators in 1D
        Gx=polyadic({{coords{1},H}});

    case 2

        % Generate normalised gradient operators in 2D
        Gx=polyadic({{units{2},coords{1},H}});
        Gy=polyadic({{coords{2},units{1},H}});
        
        % Rotate gradients if necessary
        if isfield(parameters,'grad_angles')

            % Rotate the two in-plane gradients
            R=[cos(parameters.grad_angles) -sin(parameters.grad_angles);
               sin(parameters.grad_angles)  cos(parameters.grad_angles)];
            Gx_new=Gx*R(1,1)+Gy*R(1,2);
            Gy_new=Gx*R(2,1)+Gy*R(2,2);
            Gx=Gx_new; Gy=Gy_new;

        end

    case 3

        % Generate normalised gradient operators
        Gx=polyadic({{units{3},units{2},coords{1},H}});
        Gy=polyadic({{units{3},coords{2},units{1},H}});
        Gz=polyadic({{coords{3},units{2},units{1},H}});
        
        % Rotate gradients if necessary
        if isfield(parameters,'grad_angles')

            % Rotate the Cartesian gradients by the supplied Euler angles
            R=euler2dcm(parameters.grad_angles);
            Gx_new=Gx*R(1,1)+Gy*R(1,2)+Gz*R(1,3);
            Gy_new=Gx*R(2,1)+Gy*R(2,2)+Gz*R(2,3);
            Gz_new=Gx*R(3,1)+Gy*R(3,2)+Gz*R(3,3);
            Gx=Gx_new; Gy=Gy_new; Gz=Gz_new;

        end
        
    otherwise

        % Complain and bomb out
        error('incorrect number of spatial dimensions.');
        
end

% Pack the operators
G={Gx,Gy,Gz};

end

% Consistency enforcement
function grumble(spin_system,parameters)
if spin_system.inter.magnet==0
    error('the primary magnet field must be non-zero.');
end
if isfield(parameters,'cell_centres')&&...
   ((~islogical(parameters.cell_centres))||(~isscalar(parameters.cell_centres)))
    error('parameters.cell_centres must be a logical scalar.');
end
if ~isfield(parameters,'dims')
    error('sample dimensions must be specified in parameters.dims field.');
end
if (~isnumeric(parameters.dims))||(~isreal(parameters.dims))||...
   any(parameters.dims<=0)||((numel(parameters.dims)<1)||(numel(parameters.dims)>3))
    error('parameters.dims must be a vector with one, two or three positive real elements.');
end
if ~isfield(parameters,'npts')
    error('grid point counts must be specified in parameters.npts field.');
end
if (~isnumeric(parameters.npts))||(~isreal(parameters.npts))||...
   any(parameters.npts<1)||any(mod(parameters.npts,1)~=0)||...
   ((numel(parameters.npts)<1)||(numel(parameters.npts)>3))
    error('parameters.npts must be a vector with one, two or three positive integer elements.');
end
if numel(parameters.dims)~=numel(parameters.npts)
    error('parameters.dims and parameters.npts must have the same number of elements.');
end
end

% There is nothing of any importance in life - except how well you do
% your work. Nothing. Only that. Whatever else you are, will come from
% that. It's the only measure of human value. All the codes of ethics
% they'll try to ram down your throat are just so much paper money put
% out by swindlers to fleece people of their virtues. The code of com-
% petence is the only system of morality that's on a gold standard. 
% When you grow up, you'll know what I mean.
%
% Ayn Rand, "Atlas Shrugged"

