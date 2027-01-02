% Flow in the absence of spin dynamics, but presence of two 
% unidirectional second-order chemical reactions.
%
% Simulation time: seconds.
%
% a.acharya@soton.ac.uk
% sylwia.ostrowska@kit.edu
% marcel.utz@kit.edu
% ilya.kuprov@weizmann.ac.il

function reacting_flow()

% Import hydrodynamics information
comsol.mesh_file='chip_mesh.txt';
comsol.velo_file='chip_velo.txt';
comsol.crop={[0.2868 0.2875],[0.5760 0.5790]};
comsol.inactivate=[9 10 19 30 20 25 14 13   ...
                   3372 3373 3380 3381 3382 ...
                   3386 3169 3185 3201 3054 ...
                   3077 3055 3053 3078 3186 ...
                   3168 875 899 897 877 876 ...
                   860 858 885 859 883];
mesh=comsol_import(comsol);

% No spin system here
spin_system=bootstrap();
spin_system.mesh=mesh;

% Rate constants, L/(mol*s)
k1=2.0;  % towards exo  
k2=1.0;  % towards endo

% Total rate constant for both cycloaddition channels
k_total=k1+k2;

% Diffusion coefficient
parameters.diff=1e-13; % m^2/s

% Timing parameters
dt=20; npoints=280;

% Get diffusion and flow generator
GF=flow_gen(spin_system,parameters);

% Trajectory preallocation and the initial state
traj=zeros(5,spin_system.mesh.vor.ncells,npoints+1);
traj(1,1240,1)=0.50; traj(2,1246,1)=0.25;

% Time evolution loop
for n=1:npoints

    % Keep the user informed
    report(spin_system,['chemistry time step ' int2str(n) ...
                        '/' int2str(npoints)]);

    % Transport all species for half a step
    conc=step(spin_system,1i*GF,traj(:,:,n).',dt/2);

    % Integrate the bimolecular rate law, including equal concentrations
    a=conc(:,1); b=conc(:,2);
    gap=abs(a-b);
    factor=k_total*dt*ones(size(gap));
    idx=(gap~=0);
    factor(idx)=-expm1(-k_total*dt*gap(idx))./gap(idx);
    extent=a.*b.*factor./(1+min(a,b).*factor);

    % Consume both reactants equally and partition the products
    conc(:,1:2)=conc(:,1:2)-extent;
    conc(:,3:4)=conc(:,3:4)+extent*[k1 k2]/k_total;

    % Complete the transport step
    traj(:,:,n+1)=step(spin_system,1i*GF,conc,dt/2).';

end

% Make a figure
fig=kfigure(); scale_figure([2.5 2.5]);
subplot(2,2,1); camproj('perspective'); view(-20,15); axis vis3d;
subplot(2,2,2); camproj('perspective'); view(-20,15); axis vis3d;
subplot(2,2,3); camproj('perspective'); view(-20,15); axis vis3d;
subplot(2,2,4); camproj('perspective'); view(-20,15); axis vis3d;

% Run through trajectory
for n=1:size(traj,3)

    % First reactant
    set(groot,'CurrentFigure',fig); subplot(2,2,1); cla;
    spin_system.mesh.zext=[-0.005 0.01];
    conc=squeeze(full(real(traj(1,:,n))));
    mesh_plot(spin_system,0,0);
    conc_plot(spin_system,conc');
    zlim(spin_system.mesh.zext);
    kzlabel('concentration, a.u.');
    set(gca,'DataAspectRatio',[1 1 25]);
    camorbit(0.5,0.02); ktitle('cyclopentadiene');

    % Second reactant
    set(groot,'CurrentFigure',fig); subplot(2,2,2); cla;
    spin_system.mesh.zext=[-0.005 0.01];
    conc=squeeze(full(real(traj(2,:,n))));
    mesh_plot(spin_system,0,0);
    conc_plot(spin_system,conc');
    zlim(spin_system.mesh.zext);
    kzlabel('concentration, a.u.');
    set(gca,'DataAspectRatio',[1 1 25]);
    camorbit(0.5,0.02); ktitle('acrylonitrile');

    % First product
    set(groot,'CurrentFigure',fig); subplot(2,2,3); cla;
    spin_system.mesh.zext=[-0.005 0.01]/8;
    conc=squeeze(full(real(traj(3,:,n))));
    mesh_plot(spin_system,0,0);
    conc_plot(spin_system,conc');
    zlim(spin_system.mesh.zext);
    kzlabel('concentration, a.u.');
    set(gca,'DataAspectRatio',[1 1 25/8]);
    camorbit(0.5,0.02); ktitle('exo-NBCN');

    % Second product
    set(groot,'CurrentFigure',fig); subplot(2,2,4); cla;
    spin_system.mesh.zext=[-0.005 0.01]/8;
    conc=squeeze(full(real(traj(4,:,n))));
    mesh_plot(spin_system,0,0);
    conc_plot(spin_system,conc');
    zlim(spin_system.mesh.zext);
    kzlabel('concentration, a.u.');
    set(gca,'DataAspectRatio',[1 1 25/8]);
    camorbit(0.5,0.02); ktitle('endo-NBCN');

    % Draw the frame
    drawnow();
        
end
   
end

