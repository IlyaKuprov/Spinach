% Signed chemical-shift response of the 120 us methyl proton-to-
% carbon transfer in L-alanine, as in Lindale, Sarkar, and Reif,
% arXiv:2612.01801v1, Section 2.5 and Fig. 4A. Evaluate a supplied
% Spinach pulse on the 64-point adaptive coil map with all powder,
% spatial, and paired rotor-phase weights. This uses the 120 us
% alanine_mas benchmark with a 0.5 us probe response, not the
% authors' waveform, propagator, or Fig. 4's 0.4 us rise time.
% The 29-by-29 scan is a chosen discretisation.
%
%          [raw,relative,h_ppm,c_ppm,fig]=alanine_cs_map(pulse_hz)
%
% pulse_hz   - real 4-by-241 HADES input before radial RF bounding
%              and hardware distortions, in Hz, in Hx,Hy,Cx,Cy order
% raw        - signed transfer fractions, proton rows, carbon columns
% relative   - raw divided by the maximum on this grid, or NaN if
%              no grid point has positive transfer
% h_ppm      - proton transmitter-shift row vector in ppm
% c_ppm      - carbon transmitter-shift row vector in ppm
% fig        - figure with nine reference training offsets marked
%
% The full-size scan was not run; only reduced checks and individual
% objective calls in the underlying model were tested.
%
% Powder and RF quadratures: see data/README.md.
%
% talos@spindynamics.org

function [raw,relative,h_ppm,c_ppm,fig]=alanine_cs_map(pulse_hz)

% Shift axes and the nine reference training offsets
h_ppm=-7:0.5:7;
c_ppm=-52.5:3.75:52.5;
[c_train,h_train]=meshgrid([-7.5 0 7.5],[-1 0 1]);

% Calibrate signed Hz per ppm with a unit transmitter shift on each channel
[spin_system,control]=alanine_mas('0p7a_64p',{1,1},64);
h_hz=control.offsets{1}*h_ppm;
c_hz=control.offsets{2}*c_ppm;

% Compile a single on-resonance pair before sweeping the live offsets
control.offsets={0,0};
spin_system=optimcon(spin_system,control);

% Scan the live offset values without changing catalogue dimensions
raw=zeros(numel(h_ppm),numel(c_ppm));
for k=1:numel(c_ppm)

    % Each point retains the full physical quadrature
    for n=1:numel(h_ppm)

        % Offset operators are frozen, but the two scalar coordinates are live
        spin_system.control.offsets={h_hz(n),c_hz(k)};
        [~,fidelity]=grape_xy(pulse_hz,spin_system);
        raw(n,k)=fidelity(1);

    end

end

% Keep the sign, and only normalise by a positive maximum
peak=max(raw,[],'all');
relative=NaN(size(raw));
if peak>0

    % Scale by the maximum of the entire computed grid
    relative=raw/peak;

end

% Plot the relative transfer and label the reference training offsets
fig=kfigure();
imagesc(c_ppm,h_ppm,relative,'AlphaData',isfinite(relative));
set(gca,'YDir','normal');
if peak>0

    % Do not clip any negative transfer
    clim([min(0,min(relative,[],'all')) 1]);

end
hold on;
markers=plot(c_train(:),h_train(:),'ko','MarkerFaceColor','w','MarkerSize',5);
hold off;
kxlabel('$^{13}$C transmitter shift (ppm)');
kylabel('$^1$H transmitter shift (ppm)');
kcolourbar('$\Phi/\max_{\rm grid}\Phi$');
klegend(markers,{'Reference training offsets'},'Location','northoutside');

end


