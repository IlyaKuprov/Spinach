% Test: interfaces/hnco_window | Ubiquitin HNCO quadrature windows
% Tests the indirect projection of the experimental spectrum. Syntax:
%
%                   result=test_hnco_window()
%
% Outputs:
%
%     result - comparison against cosine windows on paired samples
%
% Summation over retained F3 frequencies commutes with the real-linear
% indirect processing. Centring removes the constant baseline. Allow
% for round-off from summing 216 frequency bins in a different order.
%
% talos@spindynamics.org

function result=test_hnco_window()

% Check the experimental HNCO processing
result=new_test_result('interfaces/hnco_window','Ubiquitin HNCO quadrature windows',...
                       'both quadrature partners must receive the same cosine weight.');

% Run the example in its data directory
root_dir=fileparts(fileparts(fileparts(mfilename('fullpath'))));
old_dir=pwd;
cleaner=onCleanup(@()cd(old_dir));
cd(fullfile(root_dir,'examples','nmr_proteins','expt_data'));
hnco_ubiquitin_expt();

% Read the F2-F1 projection from the lower right panel
panel=subplot(2,2,4);
observed=get(findobj(panel,'Type','contour'),'ZData');

% Sum the retained direct frequencies before indirect processing
load('hnco_ubiquitin_expt.mat','fid');
fid=apodisation([],fid(1:64,:,:),{{'cos'},{},{}});
fid=fftshift(fft(fid,256,1),1);
proj=squeeze(real(sum(fid(41:end,:,:),1)*exp(-1i*0.75)));

% Apply the indirect windows after forming each complex sample
proj=proj(1:2:end,:)+1i*proj(2:2:end,:);
proj=real(fft(apodisation([],proj,{{'cos'},{}}),256,1));
proj=proj(:,1:2:end)-1i*proj(:,2:2:end);
reference=fftshift(real(fft(apodisation([],proj,{{},{'cos'}}),256,2)));

% Compare the projections independently of their constant baselines
result=test_close(result,'indirect projection',observed-mean(observed,'all'),...
                  reference-mean(reference,'all'),0,1e-12,...
                  'cosine weights depend on evolution time, not the component index');

end

