% Test: kernel/cg_consumers | CG consumer conventions
% Tests CG phases and their SLE and PCS consumers. Syntax:
%
%                      result=test_cg_consumers()
%
% Outputs:
%
%     result - regression result with explanatory messages
%
% Wigner product identities are checked against independent rotation
% matrices, with unequal left and right projections. PCS is checked
% against the point model and non-axial distributed point sources.
%
% ilya.kuprov@weizmann.ac.il

function result=test_cg_consumers()

% Initialise the result
result=new_test_result('kernel/cg_consumers','CG consumer conventions',...
                       'Preserve CG phases, Wigner projections, and multipole PCS.');

% Check antisymmetric coupling before two coefficients can cancel its phase
result=test_close(result,'singlet reversed projections',...
                  clebsch_gordan(0,0,0.5,-0.5,0.5,0.5),-1/sqrt(2),1e-14,0,...
                  'reversing the singlet projections reverses its sign');
for q=-1:1
    direct=clebsch_gordan(2,q,2,q,1,0);
    swapped=clebsch_gordan(2,q,1,0,2,q);
    result=test_close(result,'unequal-spin exchange phase',direct,-swapped,1e-14,0,...
                      'odd L1+L2-L changes the sign when the coupled pairs are exchanged');
end

% Check maximal coupling against its factorial-free binomial expression
result=test_close(result,'maximal coupling binomial',clebsch_gordan(8,0,4,0,4,0),...
                  sqrt(nchoosek(8,4)^2/nchoosek(16,8)),1e-14,0,...
                  'maximal total spin agrees with the binomial coefficient formula');

% Build fresh SLE matrices without accepting an existing cached answer
cache_root=fileparts(which('sle_operators'));
cache_file=fullfile(cache_root,'sle_operators_rank_4_int_3_1_2.mat');
cache_exists=exist(cache_file,'file')==2;
if cache_exists
    backup_file=tempname;
    movefile(cache_file,backup_file);
    cleanup=onCleanup(@()movefile(backup_file,cache_file,'f'));
else
    cleanup=onCleanup(@()delete(cache_file));
end
[Lx,Ly,Lz,D,space_basis]=sle_operators(4,[3 1 2]);
result=test_close(result,'rotation commutator',full(Lx*Ly-Ly*Lx),full(1i*Lz),...
                  1e-13,1e-13,'spatial rotations obey angular momentum algebra');

% Evaluate normalised basis functions at non-axial Euler angles
angles=[0.31 0.73 -0.48;-0.62 1.17 0.29];
for p=1:size(angles,1)

    % Build the rotation matrices for this orientation
    values=zeros(1,size(space_basis,1));
    rotations=cell(1,5);
    for r=0:4
        rotations{r+1}=wigner(r,angles(p,1),angles(p,2),angles(p,3));
        rows=find(space_basis(:,1)==r);
        for k=rows'
            values(k)=sqrt(2*r+1)*rotations{r+1}...
                      (r+1-space_basis(k,2),r+1-space_basis(k,3));
        end
    end

    % Restrict source ranks so no product terms fall outside the basis
    for r=1:3
        sources=find(space_basis(:,1)<=4-r);
        for m=1:2*r+1
            for n=1:2*r+1
                actual=values*D{r}{m,n}(:,sources);
                expected=rotations{r+1}(m,n)*values(sources);
                result=test_close(result,'Wigner product identity',actual,expected,1e-13,1e-13,...
                                  'left and right projections reproduce the full Wigner product');
            end
        end
    end

end

% Check the point-density limit with off-diagonal susceptibility
nxyz=[4 5 7;-6 4 8;9 -7 5;3 -8 -6]; mxyz=[0.1 -0.2 0.3];
chi=[0.7 0.2 -0.3;0.2 -0.1 0.4;-0.3 0.4 -0.6];
actual=lpcs(nxyz,mxyz,0,{1/sqrt(4*pi)},chi);
expected=ppcs(nxyz,mxyz,chi);
result=test_close(result,'PCS p limit',actual,expected,1e-12,1e-13,...
                  'r-zero density reproduces p pseudocontact shifts');

% Compare a converged non-axial multipole expansion with discrete point PCS
xyz=mxyz+[0.21 -0.13 0.17;-0.16 0.23 0.11;0.09 0.07 -0.19];
weights=[0.2;0.3;0.5]; ranks=0:14;
moments=points2mult(xyz,mxyz,weights,ranks,'points');
actual=lpcs(nxyz,mxyz,ranks,moments,chi);
expected=zeros(size(actual));
for n=1:numel(weights)
    expected=expected+weights(n)*ppcs(nxyz,xyz(n,:),chi);
end
result=test_close(result,'PCS distributed p sources',actual,expected,1e-11,1e-12,...
                  'non-axial multipoles reproduce the weighted p-source PCS');

% A central population contributes only to the monopole
central=points2mult([mxyz;xyz],mxyz,[0.6;weights],ranks,'points');
result=test_close(result,'central monopole',central{1}-moments{1},0.6/sqrt(4*pi),1e-14,1e-14,...
                  'the constant spherical harmonic includes all populations');
result=test_close(result,'central higher moments',[central{2:end}],[moments{2:end}],0,0,...
                  'positive degrees vanish at the centre');

% Compare both signs of the order against the angular convention
coords=[1 2 -3;-2 1 3;0 0 -1;1 0 0]/4;
[r,theta,phi]=xyz2sph(coords(:,1),coords(:,2),coords(:,3));
for ell=0:6
    for m=-ell:ell
        ref=r.^ell.*spher_harmon(ell,m,theta,phi);
        result=test_close(result,sprintf('solid harmonic %d,%d',ell,m),...
                          solid_harmon(ell,m,coords),ref,1e-14,1e-14,...
                          'regular harmonics must reproduce the angular phase and normalisation');
    end
end

% Integrate a central grid sample with a non-unit voxel volume
[x,y,z]=ndgrid(-2:2:2);
grid=[x(:) y(:) z(:)];
density=zeros(size(grid,1),1,'like',grid);
density(all(grid==0,2))=1;
integral=points2mult(grid,[0 0 0],density,[2 0 1],'grid');
result=test_close(result,'central voxel',[integral{:}],[zeros(1,5) 8/sqrt(4*pi) zeros(1,3)],...
                  1e-14,1e-14,'grid quadrature preserves the monopole and requested rank order');

end

