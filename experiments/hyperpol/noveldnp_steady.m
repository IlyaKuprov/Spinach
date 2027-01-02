% Nuclear spin Orientation via Electron spin Locking (NOVEL) and pulsed
% solid effect (SE), steady-state version. For futher information see:
%
%              https://doi.org/10.1016/0022-2364(88)90190-4
%                  https://doi.org/10.1063/1.5000528
% 
% Syntax (call from powder context):
%
%           dnp=noveldnp_steady(spin_system,parameters,H,R,K)
%
% Parameters:
%
%     H - Hamiltonian matrix, received from 
%         context function
%
%     R - relaxation superoperator, received 
%         from context function, must be ther-
%         malised to some finite temperature
%
%     K - kinetics superoperator, received 
%         from context function
%
%     parameters.irr_powers   - microwave amplitude (aka electron
%                             nutation frequency), Hz 
%
%     parameters.coil         - detection state, a column vector
%
%     parameters.contact_dur  - contact time, seconds
%
%     parameters.shot_spacing - delay between microwave irradiation periods
%
%     parameters.flippulse    - 0: Solid Effect (no flip pulse)
%                               1: NOVEL (nominal 90-degree flip)
%
%     parameters.pulse_dur    - positive scalar duration in seconds,
%                               required only for flippulse=1 and
%                               reused for the optional flipback;
%                               use 1/(4*irr_powers) for a nominal
%                               90-degree flip at positive amplitude
%                               on resonance
%
%     parameters.flipback     - 0: NOVEL without flipback pulse
%                               1: NOVEL with flipback pulse
%
%     parameters.addshift     - shift to centre the field profile
%
%     parameters.el_offs      - microwave resonance offsets
%
% Output:
%
%     dnp                     - steady state observable on the de-
%                               tection state vector as a function
%                               of microwave resonance offset
%
% shebha-anandhi.jegadeesan@uni-konstanz.de
% ilya.kuprov@weizmann.ac.il
% guinevere.mathies@uni-konstanz.de
%
% <https://spindynamics.org/wiki/index.php?title=noveldnp_steady.m>

function dnp=noveldnp_steady(spin_system,parameters,H,R,K)

% Check consistency
grumble(parameters,H,R,K);

% Build electron operators
Ex=operator(spin_system,'Lx','electrons');
Ey=operator(spin_system,'Ly','electrons');
Ez=operator(spin_system,'Lz','electrons');

% Assemble the Liouvillian
L=H+1i*R+1i*K;

% Loop over offsets
dnp=zeros(size(parameters.el_offs),'like',1i);
for n=1:numel(parameters.el_offs)

    % Add rotating frame offset terms to the Liouvillian
    L_curr=L+2*pi*(parameters.el_offs(n)+parameters.addshift)*Ez;

    % Choose between NOVEL and solid-effect irradiation
    if parameters.flippulse % NOVEL
    
        % Add microwave irradiation along X during the finite flip pulse
        L_pulse=L_curr+2*pi*parameters.irr_powers*(Ex*cosd(0)+Ey*sind(0));
        
        % Add microwave irradiation along -Y during the contact pulse
        L_contact=L_curr+2*pi*parameters.irr_powers*(Ex*cosd(270)+Ey*sind(270));
    
        % Compute and clean up NOVEL propagator
        P=propagator(spin_system,L_contact,parameters.contact_dur)*...
          propagator(spin_system,L_pulse,parameters.pulse_dur);
        P=clean_up(spin_system,P,spin_system.tols.prop_chop);
    
        % Include the optional flipback pulse
        if parameters.flipback

            % Add microwave irradiation along -X during the finite flipback pulse
            L_flipback=L_curr+2*pi*parameters.irr_powers*(Ex*cosd(180)+Ey*sind(180));

            % Compute and clean up NOVEL w flipback propagator
            P=propagator(spin_system,L_flipback,parameters.pulse_dur)*P;
            P=clean_up(spin_system,P,spin_system.tols.prop_chop);

        end

    else % SE
 
        % Add microwave irradiation during the contact pulse along -Y
        L_contact=L_curr+2*pi*parameters.irr_powers*(Ex*cosd(270)+Ey*sind(270));
    
        % Compute and clean up SE propagator
        P=propagator(spin_system,L_contact,parameters.contact_dur);
        P=clean_up(spin_system,P,spin_system.tols.prop_chop);
    
    end

    % Shot spacing delay
    P=propagator(spin_system,L_curr,parameters.shot_spacing)*P;
    P=clean_up(spin_system,P,spin_system.tols.prop_chop);

    % Compute the steady state
    rho=steady(spin_system,P,[],'newton');
   
    % Get the observable at the steady state
    dnp(n)=gather(parameters.coil'*rho);

end

end

% Consistency enforcement
function grumble(parameters,H,R,K)
if (~isnumeric(H))||(~isnumeric(R))||(~isnumeric(K))||...
   (~ismatrix(H))||(~ismatrix(R))||(~ismatrix(K))
    error('H, R and K arguments must be matrices.');
end
if ~isfield(parameters,'irr_powers')
    error('electron Rabi frequency must be specified in parameters.irr_powers variable.');
end
if (~isnumeric(parameters.irr_powers))||(~isreal(parameters.irr_powers))||...
   (~isscalar(parameters.irr_powers))||(parameters.irr_powers<0)
    error('parameters.irr_powers must be a non-negative real scalar.');
end
if ~isfield(parameters,'coil')
    error('detection state must be specified in parameters.coil variable.');
end
if (~isnumeric(parameters.coil))||(~iscolumn(parameters.coil))
    error('parameters.coil must be a column vector.');
end
if ~isfield(parameters,'contact_dur')
    error('the contact time must be specified in parameters.contact_dur variable.');
end
if (~isnumeric(parameters.contact_dur))||(~isreal(parameters.contact_dur))||...
   (~isscalar(parameters.contact_dur))||(parameters.contact_dur<0)
    error('parameters.contact_dur must be a non-negative real scalar.');
end
if ~isfield(parameters,'shot_spacing')
    error('the delay between microwave irradiation periods must be specified in parameters.shot_spacing variable.');
end
if (~isnumeric(parameters.shot_spacing))||(~isreal(parameters.shot_spacing))||...
   (~isscalar(parameters.shot_spacing))||(parameters.shot_spacing<0)
    error('parameters.shot_spacing must be a non-negative real scalar.');
end
if ~isfield(parameters,'flippulse')
    error('flip pulse switch must be specified in parameters.flippulse variable.');
end
if ((parameters.flippulse~=1)&&(parameters.flippulse~=0))
    error('parameters.flippulse can only be 0 or 1.');
end
if ~isfield(parameters,'flipback')
    error('flipback pulse switch must be specified in parameters.flipback variable.');
end
if ((parameters.flipback~=1)&&(parameters.flipback~=0))
    error('parameters.flipback can only be 0 or 1.');
end
if parameters.flippulse&&(~isfield(parameters,'pulse_dur'))
    error('pulse duration should be specified in parameters.pulse_dur variable.');
end
if isfield(parameters,'pulse_dur')
    if (~isnumeric(parameters.pulse_dur))||(~isreal(parameters.pulse_dur))||...
       (~isscalar(parameters.pulse_dur))||(parameters.pulse_dur<=0)
        error('parameters.pulse_dur must be a positive real scalar.');
    end
end
if ~isfield(parameters,'addshift')
    error('a shift to center the field profile must be specified in parameters.addshift variable.');
end
if (~isnumeric(parameters.addshift))||(~isreal(parameters.addshift))||...
   (~isscalar(parameters.addshift))
    error('parameters.addshift must be a real scalar.');
end
if ~isfield(parameters,'el_offs')
    error('the microwave resonance offsets must be specified in parameters.el_offs variable.');
end
if (~isnumeric(parameters.el_offs))||(~isreal(parameters.el_offs))
    error('parameters.el_offs must be an array of real numbers.');
end
end

% Nothing was your own except the few
% cubic centimetres inside your skull.
%
% George Orwell, "1984"

