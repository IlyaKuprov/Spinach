% Draws hyperfine tensors and their eigensystems. Two styles are
% implemented:
%
%   A. Ellipsoids (symmetric tensors only):
%
%      1. A unit sphere in a Cartesian space is scaled by 
%         abs(Axx) in the x direction, abs(Ayy) in the y 
%         direction and abs(Azz) in the z direction, where
%         Axx, Ayy, and Azz are the eigenvalues in the
%         input tensor units. The scaling factor below
%         multiplies all three semiaxes.
%
%      2. A set of axes is drawn inside the sphere with a 
%         red axis for a positive eigenvalue, and a blue
%         axis for a negative one.
%
%      3. The sphere is translated to the point of corres-
%         ponding nucleus and rotated into the molecular 
%         frame of reference.
%
%   B. Spherical harmonics (default):
%
%      1. The matrix is converted into irreducible spheri-
%         cal tensor operator coefficients.
%
%      2. The coefficients are placed in front of the cor-
%         responding spherical harmonics, which are plot-
%         ted in three dimensions and translated to the po-
%         int of the corresponding nucleus.
%
% Syntax:
%
%       hfc_display(props,atoms,scaling,conmatrix,options)
%
% Arguments:
%
%               props - output of gparse.m function
%
%               atoms - a cell array of element symbols
%                       or a vector of integers, indica-
%                       ting the atoms for which hyper-
%                       fine tensors should be visuali-
%                       sed, e.g. {'C','H'} or [1 2 5]
%
%             scaling - molecular coordinate units per input
%                       tensor unit (angstroms per gauss for
%                       gparse output)
%
%           conmatrix - binary connectivity matrix, 1
%                       if a pair of atoms should be
%                       connected by a bond. If an em-
%                       pty vector is supplied, 1.6 
%                       Angstrom cutoff distance is used
%
%       options.style - 'ellipsoids' or 'harmonics'
%
%    options.kill_iso - set to true() to eliminate the
%                       isotropic parts of tensors be-
%                       fore plotting
%
%    options.numbers  - set to true() to display atom
%                       numbers
%
%    options.symbols  - set to false() to not display
%                       atom symbols
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=hfc_display.m>

function hfc_display(props,atoms,scaling,conmatrix,options)

% Check consistency
grumble(props,atoms,scaling,conmatrix);

% Set defaults
if (~exist('options','var'))||...
   (~isfield(options,'style'))
    options.style='harmonics';
end
if (~exist('options','var'))||...
   (~isfield(options,'kill_iso'))
    options.kill_iso=false();
end
if (~exist('options','var'))||...
   (~isfield(options,'numbers'))
    options.numbers=false();
end
if (~exist('options','var'))||...
   (~isfield(options,'symbols'))
    options.symbols=true();
end
    
% Set up graphics
light('Position',[-2, 2,20]); 
light('Position',[10,10,10]); hold('on');

% Draw the molecule
molplot(props.std_geom,conmatrix);

% Sample a unit sphere
k=5; npts=2^k-1; 
theta=linspace(0,pi,npts);
phi=linspace(0,2*pi,npts);
[T,P]=ndgrid(theta,phi);
X=sin(T).*cos(P); X=X(:)';
Y=sin(T).*sin(P); Y=Y(:)';
Z=cos(T);         Z=Z(:)';

% Atoms by number or name
if isnumeric(atoms)
    idx=atoms(:)';
elseif iscell(atoms)
    idx=find(ismember(props.symbols,atoms(:)));
else
    error('incorrect atoms specification.');
end

% Loop over atoms
for n=idx
    
    % Get the current tensor
    hfc=props.hfc.full.matrix{n};

    % Eliminate the isotroic part
    if options.kill_iso
        hfc=hfc-eye(3)*trace(hfc)/3;
    end

    % Pick the style
    switch options.style

        case 'ellipsoids'  % Ellipsoid plots

            % Diagonalise the tensor
            [eigvecs,eigvals]=eig(hfc,'vector');

            % Make sure the tensor is symmetric
            if norm(eigvecs'*eigvecs-eye(3),2)>1e-3
                error('significant antisymmetry found, use options.style=''harmonics''');
            end

            % Scale vertex coordinates
            coords=[X*eigvals(1)*scaling;
                    Y*eigvals(2)*scaling;
                    Z*eigvals(3)*scaling];

            % Rotate vertex coordinates
            coords=eigvecs*coords;

            % Translate vertex coordinates
            coords=coords+props.std_geom(n,:)';

            % Reshape for plotting
            Xp=reshape(coords(1,:),[npts npts]);
            Yp=reshape(coords(2,:),[npts npts]);
            Zp=reshape(coords(3,:),[npts npts]);

            % Simple grey colour
            Cp=ones([npts npts 3])/2;

            % Draw the surface
            surf(Xp,Yp,Zp,Cp,'FaceAlpha',0.5,'LineStyle','none',...
                             'FaceColor','flat','FaceLighting','flat');

            % Scale eigenvectors
            vector_a=eigvecs(:,1)*eigvals(1)*scaling;
            vector_b=eigvecs(:,2)*eigvals(2)*scaling;
            vector_c=eigvecs(:,3)*eigvals(3)*scaling;

            % Colour eigenvectors
            col_a='r-'; col_b='r-'; col_c='r-';
            if eigvals(1)<0, col_a='b-'; end
            if eigvals(2)<0, col_b='b-'; end
            if eigvals(3)<0, col_c='b-'; end

            % Draw eigenvectors
            plot3([props.std_geom(n,1)-vector_a(1) props.std_geom(n,1)+vector_a(1)],...
                  [props.std_geom(n,2)-vector_a(2) props.std_geom(n,2)+vector_a(2)],...
                  [props.std_geom(n,3)-vector_a(3) props.std_geom(n,3)+vector_a(3)],col_a,'LineWidth',1);
            plot3([props.std_geom(n,1)-vector_b(1) props.std_geom(n,1)+vector_b(1)],...
                  [props.std_geom(n,2)-vector_b(2) props.std_geom(n,2)+vector_b(2)],...
                  [props.std_geom(n,3)-vector_b(3) props.std_geom(n,3)+vector_b(3)],col_b,'LineWidth',1);
            plot3([props.std_geom(n,1)-vector_c(1) props.std_geom(n,1)+vector_c(1)],...
                  [props.std_geom(n,2)-vector_c(2) props.std_geom(n,2)+vector_c(2)],...
                  [props.std_geom(n,3)-vector_c(3) props.std_geom(n,3)+vector_c(3)],col_c,'LineWidth',1);

        case 'harmonics'  % Spherical harmonic plots

            % Get IST coefficients
            [rank0,rank1,rank2]=mat2sphten(hfc);

            % Compute radii
            R=real(rank0   *spher_harmon(0,0,T,P) +...
                   rank1(1)*spher_harmon(1,+1,T,P)+...
                   rank1(2)*spher_harmon(1, 0,T,P)+...
                   rank1(3)*spher_harmon(1,-1,T,P)+...
                   rank2(1)*spher_harmon(2,+2,T,P)+...
                   rank2(2)*spher_harmon(2,+1,T,P)+...
                   rank2(3)*spher_harmon(2, 0,T,P)+...
                   rank2(4)*spher_harmon(2,-1,T,P)+...
                   rank2(5)*spher_harmon(2,-2,T,P)); R=R(:)';

            % Scale vertex coordinates
            coords=scaling*[R.*X; R.*Y; R.*Z];

            % Translate vertex coordinates
            coords=coords+props.std_geom(n,:)';

            % Reshape for plotting
            Xp=reshape(coords(1,:),[npts npts]);
            Yp=reshape(coords(2,:),[npts npts]);
            Zp=reshape(coords(3,:),[npts npts]);

            % Red for pos, blue for neg
            Cp=zeros([npts npts 3]);
            Cp(:,:,1)=(reshape(R,[npts npts])>0)/2;
            Cp(:,:,3)=(reshape(R,[npts npts])<0)/2;

            % Draw the surface
            surf(Xp,Yp,Zp,Cp,'FaceAlpha',0.25,'LineStyle','none',...
                             'FaceColor','flat','FaceLighting','flat');

        otherwise

            % Complain and bomb out
            error('unknown plotting style');

    end

end

% Add atom numbers
if options.numbers
    for n=1:size(props.std_geom,1)
        text(props.std_geom(n,1),...
             props.std_geom(n,2),...
             props.std_geom(n,3),int2str(n));
    end
end

% Add symbol labels
if options.symbols
    for n=1:size(props.std_geom,1)
        text(props.std_geom(n,1),...
             props.std_geom(n,2),...
             props.std_geom(n,3),props.symbols{n});
    end
end

% Tidy up the picture
axis('square'); axis tight; axis equal;
set(gca,'Projection','perspective',...
        'XTickLabel',[],'YTickLabel',[],...
        'ZTickLabel',[],'TickLength',[0 0]);
cameratoolbar('SetMode','orbit');
cameratoolbar('SetCoordSys','none'); 
box on; kgrid;

end

% Consistency enforcement
function grumble(props,atoms,scaling,conmatrix)
if ~isfield(props,'std_geom')
    error('Gaussian data structure does not contain std_geom field.');
end
if ~isfield(props,'symbols')
    error('Gaussian data structure does not contain symbols field.');
end
if (~isfield(props,'hfc'))||(~isfield(props.hfc,'full'))||...
   (~isfield(props.hfc.full,'matrix'))
    error('props structure does not contain hyperfine coupling matrices.');
end
if iscell(atoms)
    if ~all(cellfun(@ischar,atoms),'all')
        error('when a cell array, atoms must contain character strings.');
    end
elseif isnumeric(atoms)
    if (~isreal(atoms))||any(atoms<1,'all')||any(mod(atoms,1),'all')
        error('when a vector, atoms must contain positive integers.');
    end
    if any(atoms>numel(props.symbols),'all')
        error('specified index exceeds the number of atoms.');
    end
else
    error('atoms must be a vector of integers or a cell array of strings.');
end
if (~isnumeric(scaling))||(~isreal(scaling))||...
   (~isscalar(scaling))||(scaling<=0)
    error('scaling must be a positive real number.');
end
if ~isempty(conmatrix)
    if (size(conmatrix,1)~=size(conmatrix,2))||...
       (size(conmatrix,1)~=size(props.std_geom,1))
        error(['conmatrix must be a logical square matrix '...
               'of the same dimension as the number of atoms.']);
    end
end
end

% The record for the shortest ever postdoc term in IK's group belongs
% to Gaby Slavcheva - 6 hours. She had turned up on a Monday morning, 
% went through a tour of the lab, a tour of the computing systems and
% an introduction to the SVN repositories that the group operates. IK
% explained that the repositories keep track of everyone's contributi-
% on to every project in a rigorous and objective way, making it easy
% to attribute credit, blame and to decide the author list of each pa-
% per. Gaby resigned her post that same evening, citing "draconian re-
% strictions" on her "academic freedom", and claiming two months' pay
% from Southampton's hapless HR department.
%
% IK did not object. Last thing he heard many years down the line was
% that, with over 100 peer-reviewed papers and at the age of 56, Gaby
% was a postdoc at the University of Bath.

