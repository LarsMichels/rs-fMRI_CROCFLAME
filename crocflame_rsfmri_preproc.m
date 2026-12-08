%% CROCFLAMEacute - resting-state fMRI preprocessing (SPM12) incl. framewise displacement
%  Sequence: ep2d_pace_p2 (2D EPI with PACE prospective motion correction),
%  TR 2.2 s, 34 slices, 240 volumes (8:56 min), 2.5 x 2.5 x 3 mm.
%
%  Steps per participant
%    1  find the fMRI and T1 DICOM folders of the session
%    2  DICOM -> NIfTI (MATLAB reader for Siemens XA enhanced DICOM;
%       SPM's converter for classic/mosaic DICOM)
%    3  remove dummy volumes (cfg.nDummy)
%    4  optional slice-timing correction
%    5  realignment to the mean image (SPM) -> 6 motion parameters
%    6  framewise displacement (Power et al. 2012; rotations on a 50 mm sphere),
%       DVARS, outlier volumes (FD > 0.5 mm), QC figure
%    7  coregistration mean EPI -> T1, SPM12 segmentation of the T1
%    8  normalisation to MNI (nonlinear, 2 mm), smoothing (6 mm FWHM)
%    9  denoising: 24 motion parameters, WM and CSF signals (eroded masks),
%       spike regressors, linear trend, band-pass 0.01-0.08 Hz
%   10  summary table for all participants (motion_summary.csv)
%
%  Note on PACE: motion is corrected prospectively during scanning, so the
%  realignment parameters show only residual motion - FD is a lower bound
%  of true head motion. Report it as "residual FD".
%
%  Requirements: MATLAB R2020b+, Image Processing Toolbox, SPM12 on the path
%  (or set cfg.spmDir). Lars Michels group, Neuroradiology USZ - 2026-12-08

function crocflame_rsfmri_preproc
close all;
%% ===================== CONFIG ==========================================
cfg = struct();
cfg.dataRoot = 'D:\crocflame';                          % local copy (faster than Q:)
cfg.outRoot  = 'D:\crocflame\Analysis\rsfMRI';
cfg.subjects = {'Pilot04_220726', 'Pilot06_140926'};   % folders below dataRoot
% fMRI folders (D:\crocflame\Pilot04_220726\ep2d_pace_p2_35_MR, ...\Pilot06_140926\ep2d_pace_p2_50_MR)
% are found automatically. If the T1 (mprage) was not copied to D:, it is
% taken from the original session on Q: (searched below this folder):
cfg.t1FallbackRoot = 'Q:\NRA-MR-Daten\CROCFLAME\data';
cfg.funcPattern = '*ep2d_pace*';                       % resting-state series
cfg.t1Pattern   = '*mprage*';                          % T1 of the same session
cfg.spmDir   = '';          % e.g. 'Q:\NRA-MR-Daten\michels\programme\spm12'

cfg.TR       = 2.2;         % s (overwritten by the DICOM value if found)
cfg.nDummy   = 0;           % volumes to discard (Siemens already discards dummies)
cfg.doSliceTiming = false;  % PACE EPI, TR 2.2 s: optional
cfg.sliceOrder = 'interleaved';   % Siemens interleaved; for even slice numbers
                                  % Siemens starts with slice 2 (handled below)
cfg.fdRadius = 50;          % mm, head radius for rotations (Power 2012)
cfg.fdThr    = [0.2 0.5];   % mm: report % volumes above; spikes > fdThr(2)
cfg.fwhm     = 6;           % mm smoothing
cfg.vox      = [2 2 2];     % mm MNI voxel size
cfg.bandpass = [0.01 0.08]; % Hz
cfg.doDenoise = true;
cfg.overwrite = false;      % true: redo all steps

%% ===================== RUN =============================================
if exist('spm', 'file') ~= 2 && ~isempty(cfg.spmDir), addpath(cfg.spmDir); end
assert(exist('spm', 'file') == 2, 'SPM12 not found: set cfg.spmDir.');
spm('defaults', 'fmri'); spm_jobman('initcfg'); spm_get_defaults('cmdline', true);
if ~exist(cfg.outRoot, 'dir'), mkdir(cfg.outRoot); end
diary(fullfile(cfg.outRoot, sprintf('rsfmri_log_%s.txt', datestr(now, 'yyyymmdd_HHMMSS'))));

S = table();
for s = 1:numel(cfg.subjects)
    fprintf('\n================ %s ================\n', cfg.subjects{s});
    try
        r = processSubject(cfg, cfg.subjects{s});
        S = [S; struct2table(r)]; %#ok<AGROW>
    catch ME
        fprintf(2, 'ERROR in %s: %s\n', cfg.subjects{s}, ME.message);
        for k = 1:min(3, numel(ME.stack)), fprintf(2, '   at %s (line %d)\n', ME.stack(k).name, ME.stack(k).line); end
    end
end
if ~isempty(S)
    writetable(S, fullfile(cfg.outRoot, 'motion_summary.csv'));
    disp(S);
end
diary off;
end

%% ===================== PER SUBJECT =====================================
function r = processSubject(cfg, subj)
    sDir = fullfile(cfg.dataRoot, subj);
    fd = dir(fullfile(sDir, '**', cfg.funcPattern)); fd = fd([fd.isdir]);
    assert(~isempty(fd), 'No fMRI folder (%s) below %s', cfg.funcPattern, sDir);
    if numel(fd) > 1, warning('%d fMRI series found - using the last one.', numel(fd)); end
    fd = fd(end); funcDir = fullfile(fd.folder, fd.name);
    td = dir(fullfile(fd.folder, cfg.t1Pattern)); td = td([td.isdir]);
    if isempty(td), td = dir(fullfile(sDir, '**', cfg.t1Pattern)); td = td([td.isdir]); end
    if isempty(td) && ~isempty(cfg.t1FallbackRoot)
        fprintf('T1 not found below %s - searching %s ...\n', sDir, fullfile(cfg.t1FallbackRoot, subj));
        td = dir(fullfile(cfg.t1FallbackRoot, subj, '**', cfg.t1Pattern)); td = td([td.isdir]);
    end
    assert(~isempty(td), 'No T1 folder (%s) found for %s - copy the mprage folder next to the fMRI folder.', cfg.t1Pattern, subj);
    t1Dir = fullfile(td(1).folder, td(1).name);
    fprintf('fMRI: %s\nT1  : %s\n', funcDir, t1Dir);

    oDir = fullfile(cfg.outRoot, subj); if ~exist(oDir, 'dir'), mkdir(oDir); end

    % ---- 2) DICOM -> NIfTI
    ff = fullfile(oDir, 'func.nii'); tf = fullfile(oDir, 'T1.nii');
    if ~exist(ff, 'file') || cfg.overwrite
        [F, A, TR] = readSeries(funcDir);
        if ~isnan(TR), cfg.TR = TR; end
        F = F(:,:,:,cfg.nDummy+1:end);
        write4D(F, A, ff);
        save(fullfile(oDir, 'func_info.mat'), 'TR', 'A');
    else
        load(fullfile(oDir, 'func_info.mat'), 'TR'); if ~isnan(TR), cfg.TR = TR; end
    end
    if ~exist(tf, 'file') || cfg.overwrite
        [T1, At1] = readSeries(t1Dir);
        writeSPM(T1(:,:,:,1), At1, tf, 'T1');
    end
    V = spm_vol(ff); nV = numel(V);
    fprintf('Volumes: %d, TR %.2f s, matrix %s\n', nV, cfg.TR, mat2str(V(1).dim));
    P = arrayfun(@(k) sprintf('%s,%d', ff, k), (1:nV)', 'UniformOutput', false);

    % ---- 4) slice timing (optional)
    pre = '';
    if cfg.doSliceTiming
        nS = V(1).dim(3);
        if mod(nS, 2) == 0, so = [2:2:nS 1:2:nS]; else, so = [1:2:nS 2:2:nS]; end
        mb = {}; mb{1}.spm.temporal.st.scans = {P};
        mb{1}.spm.temporal.st.nslices = nS; mb{1}.spm.temporal.st.tr = cfg.TR;
        mb{1}.spm.temporal.st.ta = cfg.TR - cfg.TR/nS; mb{1}.spm.temporal.st.so = so;
        mb{1}.spm.temporal.st.refslice = so(round(nS/2)); mb{1}.spm.temporal.st.prefix = 'a';
        spm_jobman('run', mb); pre = 'a';
        P = strrep(P, ff, fullfile(oDir, ['a' 'func.nii']));
    end

    % ---- 5) realignment (estimate + reslice, mean image)
    fprintf('Realignment ...\n');
    mb = {};
    mb{1}.spm.spatial.realign.estwrite.data = {P};
    mb{1}.spm.spatial.realign.estwrite.eoptions = struct('quality',0.9,'sep',4,'fwhm',5,'rtm',1,'interp',2,'wrap',[0 0 0],'weight','');
    mb{1}.spm.spatial.realign.estwrite.roptions = struct('which',[2 1],'interp',4,'wrap',[0 0 0],'mask',1,'prefix','r');
    spm_jobman('run', mb);
    rp = load(fullfile(oDir, ['rp_' pre 'func.txt']));
    rf = fullfile(oDir, ['r' pre 'func.nii']); mf = fullfile(oDir, ['mean' pre 'func.nii']);

    % ---- 6) framewise displacement, DVARS, QC
    d = [zeros(1,6); diff(rp)];
    d(:,4:6) = d(:,4:6) * cfg.fdRadius;                 % rad -> mm on 50 mm sphere
    FD = sum(abs(d), 2);
    msk = spm_read_vols(spm_vol(mf)); msk = msk > 0.3*prctile(msk(:), 98);
    Vr = spm_vol(rf); Y = zeros(nnz(msk), nV, 'single');
    for t = 1:nV, v = spm_read_vols(Vr(t)); Y(:, t) = v(msk); end
    Yn = 1000 * Y ./ mean(Y(:));                          % grand-mean scaling
    DV = [0, sqrt(mean(diff(Yn, 1, 2).^2, 1))]';          % DVARS
    spikes = FD > cfg.fdThr(2);
    writematrix([FD DV spikes], fullfile(oDir, 'FD_DVARS_spikes.txt'), 'Delimiter', '\t');
    qcFigure(rp, FD, DV, cfg, subj, fullfile(oDir, 'QC_motion.png'));

    r = struct('Subject', string(subj), 'nVolumes', nV, 'TR_s', cfg.TR, ...
        'meanFD_mm', mean(FD(2:end)), 'medianFD_mm', median(FD(2:end)), 'maxFD_mm', max(FD), ...
        'pctFD_gt02', 100*mean(FD(2:end) > cfg.fdThr(1)), 'pctFD_gt05', 100*mean(FD(2:end) > cfg.fdThr(2)), ...
        'nSpikes', nnz(spikes), 'maxTrans_mm', max(max(abs(rp(:,1:3)))), ...
        'maxRot_deg', max(max(abs(rp(:,4:6))))*180/pi, 'meanDVARS', mean(DV(2:end)));
    fprintf('Mean FD %.3f mm (median %.3f, max %.2f); %.1f %% > %.1f mm; %d spikes > %.1f mm\n', ...
        r.meanFD_mm, r.medianFD_mm, r.maxFD_mm, r.pctFD_gt02, cfg.fdThr(1), r.nSpikes, cfg.fdThr(2));

    % ---- 7) coregistration mean EPI -> T1 (apply to all realigned volumes)
    fprintf('Coregistration and segmentation ...\n');
    mb = {};
    mb{1}.spm.spatial.coreg.estimate.ref = {[tf ',1']};
    mb{1}.spm.spatial.coreg.estimate.source = {[mf ',1']};
    rP = arrayfun(@(k) sprintf('%s,%d', rf, k), (1:nV)', 'UniformOutput', false);
    mb{1}.spm.spatial.coreg.estimate.other = rP;              % all realigned volumes
    mb{1}.spm.spatial.coreg.estimate.eoptions = struct('cost_fun','nmi','sep',[4 2], ...
        'tol',[0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001],'fwhm',[7 7]);
    spm_jobman('run', mb);

    % segmentation of T1 (once)
    yf = fullfile(oDir, 'y_T1.nii');
    if ~exist(yf, 'file') || cfg.overwrite
        tpm = fullfile(spm('dir'), 'tpm', 'TPM.nii'); ng = [1 1 2 3 4 2];
        mb = {}; mb{1}.spm.spatial.preproc.channel = struct('vols', {{[tf ',1']}}, 'biasreg', 0.001, 'biasfwhm', 60, 'write', [0 1]);
        for k = 1:6
            mb{1}.spm.spatial.preproc.tissue(k) = struct('tpm', {{sprintf('%s,%d', tpm, k)}}, 'ngaus', ng(k), ...
                'native', [k <= 3, 0], 'warped', [0 0]);
        end
        mb{1}.spm.spatial.preproc.warp = struct('mrf',1,'cleanup',1,'reg',[0 0.001 0.5 0.05 0.2], ...
            'affreg','mni','fwhm',0,'samp',3,'write',[0 1]);
        spm_jobman('run', mb);
    end

    % ---- 8) normalise (EPI 4D, mean EPI, tissue maps, T1) and smooth
    fprintf('Normalisation and smoothing ...\n');
    cfiles = {fullfile(oDir,'c1T1.nii'), fullfile(oDir,'c2T1.nii'), fullfile(oDir,'c3T1.nii'), fullfile(oDir,'mT1.nii')};
    mb = {};
    mb{1}.spm.spatial.normalise.write.subj.def = {yf};
    mb{1}.spm.spatial.normalise.write.subj.resample = [rP; {[mf ',1']}; strcat(cfiles(:), ',1')];
    mb{1}.spm.spatial.normalise.write.woptions = struct('bb',[-90 -126 -72; 90 90 108],'vox',cfg.vox,'interp',4,'prefix','w');
    mb{2}.spm.spatial.smooth.fwhm = [1 1 1] * cfg.fwhm;
    mb{2}.spm.spatial.smooth.dtype = 0; mb{2}.spm.spatial.smooth.im = 0; mb{2}.spm.spatial.smooth.prefix = 's';
    swf = fullfile(oDir, ['swr' pre 'func.nii']);
    % expand 4D for smoothing
    mb{2}.spm.spatial.smooth.data = arrayfun(@(k) sprintf('%s,%d', fullfile(oDir, ['wr' pre 'func.nii']), k), (1:nV)', 'UniformOutput', false);
    spm_jobman('run', mb);

    % ---- 9) denoising (nuisance regression + band-pass), residuals in MNI
    if cfg.doDenoise
        fprintf('Denoising ...\n');
        Vw = spm_vol(swf); sz = [Vw(1).dim nV];
        wc2 = spm_read_vols(spm_vol(fullfile(oDir,'wc2T1.nii'))); wc3 = spm_read_vols(spm_vol(fullfile(oDir,'wc3T1.nii')));
        wc1 = spm_read_vols(spm_vol(fullfile(oDir,'wc1T1.nii')));
        wmM  = imerode(wc2 > 0.99, ones(3,3,3)); csfM = imerode(wc3 > 0.99, ones(2,2,2));
        brain = (wc1 + wc2 + wc3) > 0.5;
        Yb = zeros(nV, nnz(brain), 'single'); wmS = zeros(nV,1); csfS = zeros(nV,1);
        for t = 1:nV
            v = spm_read_vols(Vw(t)); Yb(t,:) = v(brain); wmS(t) = mean(v(wmM)); csfS(t) = mean(v(csfM));
        end
        R24 = [rp, [zeros(1,6); diff(rp)]]; R24 = [R24, R24.^2];
        sp = zeros(nV, nnz(spikes)); sp(sub2ind(size(sp), find(spikes)', 1:nnz(spikes))) = 1;
        X = [ones(nV,1), (1:nV)'/nV, zscore(R24), zscore([wmS csfS]), sp];
        Res = Yb - single(X) * (single(pinv(X)) * Yb);
        Res = bandpassFFT(Res, cfg.TR, cfg.bandpass) + mean(Yb, 1);
        df = fullfile(oDir, ['dswr' pre 'func.nii']);
        Vo = rmfield(Vw(1), {'private'}); Vo.fname = df; Vo.dt = [spm_type('float32') 0]; Vo.pinfo = [1;0;0];
        for t = 1:nV
            v = zeros(sz(1:3), 'single'); v(brain) = Res(t,:); Vo.n = [t 1]; spm_write_vol(Vo, v);
        end
        writematrix(X, fullfile(oDir, 'nuisance_regressors.txt'), 'Delimiter', '\t');
        fprintf('Denoised data: %s (%d regressors, %d spikes)\n', df, size(X,2), nnz(spikes));
        r.WM_CSF_vox = sprintf('%d/%d', nnz(wmM), nnz(csfM));
    end
    r.outDir = string(oDir);
end

%% ===================== HELPERS =========================================
function [img, A, TR] = readSeries(dcmDir)
% Siemens XA enhanced DICOM -> MATLAB reader; classic/mosaic -> SPM converter
    f = dir(fullfile(dcmDir, '*')); f = f(~[f.isdir]);
    h1 = dicominfo(fullfile(dcmDir, f(1).name));
    TR = NaN;
    try TR = double(h1.SharedFunctionalGroupsSequence.Item_1.MRTimingAndRelatedParametersSequence.Item_1.RepetitionTime)/1000; catch, end
    if isnan(TR) && isfield(h1, 'RepetitionTime'), TR = double(h1.RepetitionTime)/1000; end
    if isfield(h1, 'NumberOfFrames') && double(h1.NumberOfFrames) > 1
        [img, ~, A] = readDicomSeries(dcmDir);
    else
        tmp = fullfile(tempdir, ['dcm_' char(java.util.UUID.randomUUID)]); mkdir(tmp);
        hdr = spm_dicom_headers(char(fullfile(dcmDir, {f.name})));
        out = spm_dicom_convert(hdr, 'all', 'flat', 'nii', tmp);
        V = spm_vol(char(out.files)); img = spm_read_vols(V); A = V(1).mat;
        rmdir(tmp, 's');
    end
end

function write4D(F, A, fname)
    V = struct('fname', fname, 'dim', size(F(:,:,:,1)), 'dt', [spm_type('float32') 0], ...
               'mat', A, 'pinfo', [1;0;0], 'descrip', 'rs-fMRI', 'n', [1 1]);
    for t = 1:size(F, 4), V.n = [t 1]; spm_write_vol(V, F(:,:,:,t)); end
end

function Y = bandpassFFT(Y, TR, band)
% ideal band-pass along time (rows), mean is restored by caller
    n = size(Y, 1); f = (0:n-1)' / (n*TR); f = min(f, 1/TR - f);
    keep = f >= band(1) & f <= band(2);
    F = fft(Y - mean(Y, 1)); F(~keep, :) = 0; Y = real(ifft(F));
end

function qcFigure(rp, FD, DV, cfg, subj, fname)
    fig = figure('Color','w','Position',[100 100 1000 760],'Visible','off');
    t = tiledlayout(fig, 4, 1, 'TileSpacing','compact','Padding','compact');
    nexttile; plot(rp(:,1:3), 'LineWidth', 1); ylabel('mm'); title('Translation (x, y, z)', 'FontWeight','normal');
    legend({'x','y','z'}, 'Box','off','Location','eastoutside'); box off;
    nexttile; plot(rp(:,4:6)*180/pi, 'LineWidth', 1); ylabel('deg'); title('Rotation (pitch, roll, yaw)', 'FontWeight','normal');
    legend({'pitch','roll','yaw'}, 'Box','off','Location','eastoutside'); box off;
    nexttile; plot(FD, 'k', 'LineWidth', 1); hold on;
    yline(cfg.fdThr(1), ':', sprintf('%.1f mm', cfg.fdThr(1))); yline(cfg.fdThr(2), '--', sprintf('%.1f mm', cfg.fdThr(2)));
    ylabel('mm'); title(sprintf('Framewise displacement (residual after PACE): mean %.3f mm, %d volumes > %.1f mm', ...
        mean(FD(2:end)), nnz(FD > cfg.fdThr(2)), cfg.fdThr(2)), 'FontWeight','normal'); box off;
    nexttile; plot(DV, 'Color', [0.4 0.4 0.4], 'LineWidth', 1); ylabel('a.u.'); xlabel('Volume');
    title('DVARS (signal change between volumes)', 'FontWeight','normal'); box off;
    title(t, sprintf('%s - head motion QC', strrep(subj, '_', '\_')));
    exportgraphics(fig, fname, 'Resolution', 150); close(fig);
end
function [img, info, A, meta] = readDicomSeries(dcmDir)
% Fallback without dcm2niix.
% Siemens XA (this protocol): one enhanced DICOM per volume (30 frames = slices),
% ImageComments = 'M0_SCAN' / 'LABEL' / 'CONTROL'. Classic one-slice-per-file
% DICOM is handled too. Volumes are ordered by InstanceNumber.
    f = dir(fullfile(dcmDir, '*')); f = f(~[f.isdir]);
    H = {};
    for k = 1:numel(f)
        fn = fullfile(f(k).folder, f(k).name);
        if isdicom(fn), H{end+1} = dicominfo(fn); end %#ok<AGROW>
    end
    inst = cellfun(@(h) double(h.InstanceNumber), H);
    [~, o] = sort(inst); H = H(o);
    h1 = H{1};
    isEnh = isfield(h1, 'NumberOfFrames') && double(h1.NumberOfFrames) > 1;
    if isEnh
        nV = numel(H); nZ = double(h1.NumberOfFrames);
        img = zeros(double(h1.Columns), double(h1.Rows), nZ, nV);
        for v = 1:nV
            h = H{v};
            X = double(squeeze(dicomread(h)));            % [rows cols frames]
            fg = h.PerFrameFunctionalGroupsSequence;
            sh = struct();
            if isfield(h, 'SharedFunctionalGroupsSequence'), sh = h.SharedFunctionalGroupsSequence.Item_1; end
            it1 = fg.Item_1;
            ori = double(grp(it1, sh, 'PlaneOrientationSequence').ImageOrientationPatient);
            nrm = cross(ori(1:3), ori(4:6));
            z = zeros(nZ,1); pos = zeros(nZ,3);
            for i = 1:nZ
                it = fg.(sprintf('Item_%d', i));
                pos(i,:) = double(grp(it, sh, 'PlanePositionSequence').ImagePositionPatient(:))';
                z(i) = pos(i,:) * nrm(:);
                [sl, ic] = rescaleOf(it, sh, h);
                X(:,:,i) = X(:,:,i) * sl + ic;
            end
            [~, zo] = sort(z);
            img(:,:,:,v) = permute(X(:,:,zo), [2 1 3]);
        end
        px  = grp(it1, sh, 'PixelMeasuresSequence');
        pxl = double(px.PixelSpacing(:)'); dz = double(px.SliceThickness);
        if isfield(px, 'SpacingBetweenSlices'), dz = double(px.SpacingBetweenSlices); end
        [~, iz] = min(z); orig = pos(iz,:)';
    else
        nF = numel(H); X = zeros(double(h1.Rows), double(h1.Columns), nF); z = zeros(nF,1);
        ori = h1.ImageOrientationPatient; nrm = cross(ori(1:3), ori(4:6));
        for i = 1:nF
            s = 1; o2 = 0;
            if isfield(H{i},'RescaleSlope'), s = H{i}.RescaleSlope; end
            if isfield(H{i},'RescaleIntercept'), o2 = H{i}.RescaleIntercept; end
            X(:,:,i) = double(dicomread(H{i})) * s + o2;
            z(i) = H{i}.ImagePositionPatient(:)' * nrm(:);
        end
        [~, iz] = min(z); orig = double(H{iz}.ImagePositionPatient(:));
        zr = round(z, 2); zs = unique(zr); nZ = numel(zs); nV = nF / nZ;
        assert(mod(nF, nZ) == 0, 'Images (%d) not divisible by slices (%d).', nF, nZ);
        img = zeros(size(X,2), size(X,1), nZ, nV); cnt = zeros(nZ,1);
        for i = 1:nF
            sIdx = find(zs == zr(i)); cnt(sIdx) = cnt(sIdx) + 1;
            img(:,:,sIdx,cnt(sIdx)) = X(:,:,i)';
        end
        pxl = double(h1.PixelSpacing(:)'); dz = double(h1.SliceThickness);
    end
    % report the image comments (M0_SCAN / LABEL / CONTROL)
    com = cellfun(@(h) getfieldOr(h, 'ImageComments', ''), H, 'UniformOutput', false);
    % TI per volume (Siemens XA private tag 0021,1189 in the per-frame group)
    tiv = nan(1, numel(H));
    for v = 1:numel(H)
        try
            pp = H{v}.PerFrameFunctionalGroupsSequence.Item_1.Private_0021_11fe.Item_1;
            tiv(v) = double(pp.Private_0021_1189);
        catch
        end
    end
    meta = struct('comments', {com}, 'TI_ms', tiv);
    fprintf('MATLAB DICOM reader: %d slices x %d volumes. Comments: %s ...\n', ...
        size(img,3), size(img,4), strjoin(com(1:min(5,end)), ', '));
    % minimal NIfTI header (voxel size only) for writing the result maps
    tmp = [tempname '.nii'];
    niftiwrite(single(img(:,:,:,1)), tmp);
    info = niftiinfo(tmp); delete(tmp);
    info.PixelDimensions = [pxl dz];
    % voxel (array index, 1-based) -> world. Array dim1 = DICOM column (along ori(1:3)),
    % dim2 = DICOM row (along ori(4:6)), dim3 = slices sorted along the normal.
    ori = double(ori(:)); nrm = cross(ori(1:3), ori(4:6));
    Alps = [ori(1:3)*pxl(2), ori(4:6)*pxl(1), nrm*dz, orig; 0 0 0 1];
    Alps(1:3,4) = Alps(1:3,4) - Alps(1:3,1:3)*[1;1;1];     % so that index [1 1 1] -> orig
    A = diag([-1 -1 1 1]) * Alps;                            % DICOM LPS -> NIfTI RAS
end

function g = grp(it, sh, name)
% functional group from the per-frame item, else from the shared groups
    if isfield(it, name), g = it.(name).Item_1;
    elseif isfield(sh, name), g = sh.(name).Item_1;
    else, error('DICOM field %s not found (per-frame or shared).', name); end
end

function [sl, ic] = rescaleOf(it, sh, h)
    sl = 1; ic = 0;
    if isfield(it, 'PixelValueTransformationSequence'), p = it.PixelValueTransformationSequence.Item_1;
    elseif isfield(sh, 'PixelValueTransformationSequence'), p = sh.PixelValueTransformationSequence.Item_1;
    else, p = h; end
    if isfield(p, 'RescaleSlope'), sl = double(p.RescaleSlope); end
    if isfield(p, 'RescaleIntercept'), ic = double(p.RescaleIntercept); end
end

function v = getfieldOr(h, name, def)
    if isfield(h, name) && ~isempty(h.(name)), v = char(h.(name)); else, v = def; end
end

function writeSPM(img, A, fname, descrip)
    V = struct('fname', fname, 'dim', size(img(:,:,:,1)), 'dt', [spm_type('float32') 0], ...
               'mat', A, 'pinfo', [1;0;0], 'descrip', descrip);
    spm_write_vol(V, img);
end

