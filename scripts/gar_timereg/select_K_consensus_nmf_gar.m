% ============================================================
% select_K_consensus_nmf_gar.m
%
% Consensus-NMF K selection for GAR TimeReg / PECA TRS matrices.
%
% What it does:
%   For each GAR stage TRS matrix:
%     1) prepares a non-negative TF x target-gene matrix,
%     2) tests K values, e.g. 2:10,
%     3) runs NMF many times per K,
%     4) builds a target-gene consensus clustering matrix,
%     5) calculates cophenetic correlation,
%     6) writes diagnostic plots and a suggested K table.
%
% Notes:
%   - TimeReg expects K to be provided by the user in TCRA_config.
%   - This script helps choose that stage-specific K vector.
%   - For large GAR matrices, full consensus on all target genes can be huge.
%     By default this script uses the top informative target genes per stage.
%     Increase MAX_TARGETS or set it to Inf if you have enough memory/time.
% ============================================================

clear; clc;

%% -------------------- USER CONFIG --------------------
SCRIPT_DIR = locate_script_dir();
PROJECT_ROOT = resolve_project_root(SCRIPT_DIR, pwd);
GAR_TIMEREG_ROOT = fullfile(PROJECT_ROOT, 'GAR_TimeReg');

% TimeReg input file listing stage names and TRS file paths.
% Usually this is the same file used by TCRA_config_gar.m.
TRS_INFO_FILE = pick_first_existing_file({
    fullfile(GAR_TIMEREG_ROOT, 'TimeReg', 'input_gar_timereg', 'sample_trs_info_gar.txt')
    fullfile(GAR_TIMEREG_ROOT, 'input_matlab_noheader', 'sample_trs_info_gar.noheader.txt')
    });

% Target gene names. Used only for output labels/QC. If missing, generic TG_# names are used.
TGNAME_FILE = pick_first_existing_file({
    fullfile(GAR_TIMEREG_ROOT, 'TimeReg', 'input_gar_timereg', 'TGName.txt')
    fullfile(GAR_TIMEREG_ROOT, 'output', 'TGName.txt')
    fullfile(GAR_TIMEREG_ROOT, 'input_matlab_noheader', 'TGName.txt')
    }, false);

% Output folder for K-selection results.
OUTDIR = fullfile(GAR_TIMEREG_ROOT, 'output', 'K_selection_consensus_NMF');

% Candidate module numbers to test.
K_VALUES = 2:10;

% Number of independent NMF runs per K.
% Use 50 to match the TimeReg supplementary figure; 100 is more stable but slower.
N_RUNS = 100;

% NMF settings.
NMF_MAX_ITER = 1000;
NMF_TOL_FUN  = 1e-5;
BASE_SEED    = 20260616;

% If the TF x target-gene matrix has many genes, calculating linkage/cophenetic
% on all genes is expensive. This chooses the top target genes by variance/signal.
% Suggested: 2000-5000 for diagnostics. Set to Inf to use all target genes.
MAX_TARGETS = 3000;

% Conservative K rule: choose the smallest K within this distance of max cophenetic.
% Example: 0.005 means if max coph is 0.984, choose the smallest K with coph >= 0.979.
COPHENETIC_WITHIN_MAX = 0.005;

% Parallel option. Requires Parallel Computing Toolbox.
USE_PARALLEL = true;
N_WORKERS = 8;

% Matrix preparation options.
% TimeReg's module step uses a transformed positive TRS-like matrix. This script
% log-transforms, z-scores rows, and clips negative values to zero.
USE_LOG2_TRANSFORM = true;
ROW_ZSCORE_AND_CLIP = true;

%% -------------------- SETUP --------------------
if ~exist(OUTDIR, 'dir')
    mkdir(OUTDIR);
end

fprintf('[INFO] Project root: %s\n', PROJECT_ROOT);
fprintf('[INFO] GAR_TimeReg root: %s\n', GAR_TIMEREG_ROOT);
fprintf('[INFO] TRS info file: %s\n', TRS_INFO_FILE);
fprintf('[INFO] Output dir: %s\n', OUTDIR);
fprintf('[INFO] K values: %s\n', mat2str(K_VALUES));
fprintf('[INFO] N runs per K: %d\n', N_RUNS);

[stageNames, trsFiles] = read_trs_info(TRS_INFO_FILE, GAR_TIMEREG_ROOT, PROJECT_ROOT);
numStages = numel(stageNames);
fprintf('[INFO] Found %d stages/TRS files.\n', numStages);

tgNamesAll = read_name_file_or_empty(TGNAME_FILE);

if USE_PARALLEL
    try
        pool = gcp('nocreate');
        if isempty(pool)
            parpool('local', N_WORKERS);
        end
    catch ME
        warning('[WARN] Could not start parallel pool. Continuing serially. Message: %s', ME.message);
        USE_PARALLEL = false;
    end
end

summaryRows = {};

%% -------------------- MAIN LOOP --------------------
for s = 1:numStages
    stage = stageNames{s};
    trsFile = trsFiles{s};

    fprintf('\n============================================================\n');
    fprintf('[STAGE] %s\n', stage);
    fprintf('[INFO] TRS file: %s\n', trsFile);

    stageOut = fullfile(OUTDIR, stage);
    if ~exist(stageOut, 'dir')
        mkdir(stageOut);
    end

    rawTRS = readmatrix(trsFile, 'FileType', 'text');
    rawTRS = clean_numeric_matrix(rawTRS);
    fprintf('[INFO] Raw TRS size: %d TFs x %d target genes\n', size(rawTRS,1), size(rawTRS,2));

    X = prepare_trs_for_nmf(rawTRS, USE_LOG2_TRANSFORM, ROW_ZSCORE_AND_CLIP);
    fprintf('[INFO] Prepared NMF matrix size: %d TFs x %d target genes\n', size(X,1), size(X,2));

    % Remove target genes with no remaining signal.
    keepGene = sum(X, 1) > 0;
    X = X(:, keepGene);
    fprintf('[INFO] Target genes after zero-signal filter: %d\n', size(X,2));

    % Attach names if dimensions match.
    if ~isempty(tgNamesAll) && numel(tgNamesAll) == numel(keepGene)
        tgNames = tgNamesAll(keepGene);
    else
        tgNames = make_generic_names('TG', size(X,2));
    end

    % Subset genes for feasible consensus clustering.
    [Xsub, tgSub, subIdx] = subset_informative_targets(X, tgNames, MAX_TARGETS);
    fprintf('[INFO] Target genes used for consensus diagnostics: %d\n', size(Xsub,2));

    writelines(string(tgSub(:)), fullfile(stageOut, sprintf('%s.consensus_target_genes.txt', stage)));
    writematrix(subIdx(:), fullfile(stageOut, sprintf('%s.consensus_target_gene_indices.txt', stage)), 'Delimiter', '\t');

    cophValues = nan(numel(K_VALUES), 1);
    kRows = cell(numel(K_VALUES), 4);

    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1500 950]);
    tiledlayout(ceil(numel(K_VALUES)/3), 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    for kk = 1:numel(K_VALUES)
        K = K_VALUES(kk);
        fprintf('[INFO] %s: testing K=%d (%d runs)\n', stage, K, N_RUNS);

        assignments = run_repeated_nmf_assignments(Xsub, K, N_RUNS, NMF_MAX_ITER, NMF_TOL_FUN, BASE_SEED + 10000*s + 100*K, USE_PARALLEL);
        consensus = build_consensus_matrix(assignments, K);

        [coph, order] = consensus_cophenetic_and_order(consensus);
        cophValues(kk) = coph;

        fprintf('[RESULT] %s K=%d cophenetic=%.5f\n', stage, K, coph);

        % Save matrix as MAT, not TSV, because consensus matrices can be large.
        save(fullfile(stageOut, sprintf('%s.K%d.consensus.mat', stage, K)), 'consensus', 'assignments', 'K', 'coph', 'tgSub', '-v7.3');

        nexttile;
        imagesc(consensus(order, order), [0 1]);
        axis image off;
        title(sprintf('K=%d, coph=%.5f', K, coph), 'FontSize', 11, 'Interpreter', 'none');
        colormap(parula);

        kRows{kk,1} = stage;
        kRows{kk,2} = K;
        kRows{kk,3} = coph;
        kRows{kk,4} = size(Xsub,2);
    end

    cb = colorbar;
    cb.Layout.Tile = 'east';
    sgtitle(sprintf('%s consensus NMF K selection', stage), 'Interpreter', 'none', 'FontSize', 16);

    figPng = fullfile(stageOut, sprintf('%s.consensus_NMF_K_selection.png', stage));
    exportgraphics(fig, figPng, 'Resolution', 250);
    close(fig);

    stageTable = cell2table(kRows, 'VariableNames', {'stage', 'K', 'cophenetic', 'n_target_genes_used'});
    writetable(stageTable, fullfile(stageOut, sprintf('%s.K_selection.tsv', stage)), 'FileType', 'text', 'Delimiter', '\t');

    maxCoph = max(cophValues, [], 'omitnan');
    bestIdxMax = find(cophValues == maxCoph, 1, 'first');
    bestKMax = K_VALUES(bestIdxMax);

    conservativeIdx = find(cophValues >= maxCoph - COPHENETIC_WITHIN_MAX, 1, 'first');
    bestKConservative = K_VALUES(conservativeIdx);

    fprintf('[BEST] %s max-cophenetic K=%d, conservative K=%d\n', stage, bestKMax, bestKConservative);

    summaryRows(end+1,:) = {stage, bestKMax, bestKConservative, maxCoph, figPng}; %#ok<SAGROW>
end

%% -------------------- WRITE SUMMARY --------------------
summaryTable = cell2table(summaryRows, 'VariableNames', ...
    {'stage', 'best_K_by_max_cophenetic', 'best_K_conservative', 'max_cophenetic', 'diagnostic_figure'});
writetable(summaryTable, fullfile(OUTDIR, 'GAR_TimeReg_K_selection_summary.tsv'), 'FileType', 'text', 'Delimiter', '\t');

K_max = summaryTable.best_K_by_max_cophenetic';
K_conservative = summaryTable.best_K_conservative';

fid = fopen(fullfile(OUTDIR, 'GAR_TimeReg_K_vectors_for_TCRA_config.txt'), 'wt');
fprintf(fid, '%% Paste one of these into TCRA_config_gar.m\n');
fprintf(fid, '%% Max-cophenetic K vector:\n');
fprintf(fid, 'K = [%s];\n\n', sprintf('%d ', K_max));
fprintf(fid, '%% Conservative K vector, smallest K within %.4f of max cophenetic:\n', COPHENETIC_WITHIN_MAX);
fprintf(fid, 'K = [%s];\n', sprintf('%d ', K_conservative));
fclose(fid);

fprintf('\n[DONE] K selection complete.\n');
fprintf('[SUMMARY] %s\n', fullfile(OUTDIR, 'GAR_TimeReg_K_selection_summary.tsv'));
fprintf('[K VECTOR] %s\n', fullfile(OUTDIR, 'GAR_TimeReg_K_vectors_for_TCRA_config.txt'));

%% ============================================================
%% Helper functions
%% ============================================================

function [stageNames, trsFiles] = read_trs_info(infoFile, garTimeregRoot, projectRoot)
    if ~isfile(infoFile)
        error('TRS info file not found: %s', infoFile);
    end

    baseDir = fileparts(infoFile);
    C = readcell(infoFile, 'FileType', 'text', 'Delimiter', {'\t', ' '}, 'MultipleDelimsAsOne', true);
    C = C(~all(cellfun(@is_missing_cell, C), 2), :);

    n = size(C,1);
    stageNames = cell(n,1);
    trsFiles = cell(n,1);

    for i = 1:n
        row = C(i,:);
        row = row(~cellfun(@is_missing_cell, row));

        if numel(row) == 1
            f = char(string(row{1}));
            [~, nm, ~] = fileparts(f);
            stage = nm;
        else
            stage = char(string(row{1}));
            f = char(string(row{2}));
        end

        if ~isfile(f)
            f = resolve_trs_path(f, baseDir, garTimeregRoot, projectRoot);
        end

        if ~isfile(f)
            error('TRS file listed in %s was not found: %s', infoFile, f);
        end

        stageNames{i} = sanitize_name(stage);
        trsFiles{i} = f;
    end
end

function scriptDir = locate_script_dir()
    scriptPath = mfilename('fullpath');

    if isempty(scriptPath)
        st = dbstack('-completenames');
        if ~isempty(st)
            scriptPath = st(1).file;
        end
    end

    if isempty(scriptPath)
        error('Could not determine the script location.');
    end

    scriptDir = fileparts(scriptPath);
end

function projectRoot = resolve_project_root(scriptDir, currentDir)
    candidates = {
        fileparts(fileparts(scriptDir))
        currentDir
        fileparts(currentDir)
        };

    for i = 1:numel(candidates)
        root = candidates{i};
        if isfolder(fullfile(root, 'GAR_TimeReg'))
            projectRoot = root;
            return;
        end
    end

    error(['Could not locate GAR_TimeReg relative to the script or current ' ...
           'working directory. Start MATLAB from the repo root, or update ' ...
           'resolve_project_root().']);
end

function outPath = pick_first_existing_file(candidates, required)
    if nargin < 2
        required = true;
    end

    outPath = '';
    for i = 1:numel(candidates)
        candidate = candidates{i};
        if isfile(candidate)
            outPath = candidate;
            return;
        end
    end

    if required
        error('None of the expected files were found:\n%s', strjoin(candidates, '\n'));
    end
end

function resolvedPath = resolve_trs_path(filePath, baseDir, garTimeregRoot, projectRoot)
    candidates = {
        fullfile(baseDir, filePath)
        fullfile(pwd, filePath)
        };

    if ~is_absolute_path(filePath)
        candidates{end+1} = fullfile(projectRoot, filePath); %#ok<AGROW>
    end

    remappedPath = remap_to_current_gar_root(filePath, garTimeregRoot);
    if ~isempty(remappedPath)
        candidates{end+1} = remappedPath; %#ok<AGROW>
    end

    resolvedPath = filePath;
    for i = 1:numel(candidates)
        candidate = candidates{i};
        if isfile(candidate)
            resolvedPath = candidate;
            return;
        end
    end
end

function remappedPath = remap_to_current_gar_root(filePath, garTimeregRoot)
    remappedPath = '';
    pathStr = char(string(filePath));
    pathStr = strrep(pathStr, '\', '/');

    token = '/GAR_TimeReg/';
    idx = strfind(pathStr, token);
    if isempty(idx)
        return;
    end

    suffix = pathStr(idx(1) + numel(token):end);
    if isempty(suffix)
        remappedPath = garTimeregRoot;
    else
        pathParts = regexp(suffix, '/', 'split');
        remappedPath = fullfile(garTimeregRoot, pathParts{:});
    end
end

function tf = is_absolute_path(pathStr)
    pathStr = char(string(pathStr));
    tf = startsWith(pathStr, '/') || ~isempty(regexp(pathStr, '^[A-Za-z]:[\\/]', 'once'));
end

function tf = is_missing_cell(x)
    if isempty(x)
        tf = true;
    elseif ismissing(string(x))
        tf = true;
    elseif strlength(strtrim(string(x))) == 0
        tf = true;
    else
        tf = false;
    end
end

function out = sanitize_name(x)
    out = char(string(x));
    out = regexprep(out, '[^A-Za-z0-9_\-]', '_');
end

function names = read_name_file_or_empty(nameFile)
    names = {};
    if isfile(nameFile)
        C = readcell(nameFile, 'FileType', 'text');
        C = C(:);
        C = C(~cellfun(@is_missing_cell, C));
        names = cellfun(@(x) char(string(x)), C, 'UniformOutput', false);
    else
        warning('[WARN] Name file not found; using generic target names: %s', nameFile);
    end
end

function names = make_generic_names(prefix, n)
    names = cell(n,1);
    for i = 1:n
        names{i} = sprintf('%s_%d', prefix, i);
    end
end

function X = clean_numeric_matrix(X)
    X = double(X);
    X(~isfinite(X)) = 0;

    % Drop completely empty rows/columns if readmatrix produced padding.
    X = X(any(X ~= 0, 2), :);
    X = X(:, any(X ~= 0, 1));

    if isempty(X)
        error('Loaded TRS matrix is empty after cleaning.');
    end
end

function X = prepare_trs_for_nmf(TRS, useLog2, rowZscoreClip)
    X = TRS;
    X(X < 0) = 0;

    if useLog2
        X = log2(X + 1);
    end

    if rowZscoreClip
        mu = mean(X, 2, 'omitnan');
        sd = std(X, 0, 2, 'omitnan');
        sd(sd == 0 | ~isfinite(sd)) = 1;
        X = (X - mu) ./ sd;
        X(X < 0) = 0;
    end

    X(~isfinite(X)) = 0;
end

function [Xsub, namesSub, idx] = subset_informative_targets(X, names, maxTargets)
    nGenes = size(X,2);
    if isinf(maxTargets) || nGenes <= maxTargets
        idx = 1:nGenes;
    else
        v = var(X, 0, 1, 'omitnan');
        signal = mean(X > 0, 1, 'omitnan');
        score = v .* signal;
        [~, ord] = sort(score, 'descend');
        idx = sort(ord(1:maxTargets));
    end
    Xsub = X(:, idx);
    namesSub = names(idx);
end

function assignments = run_repeated_nmf_assignments(X, K, nRuns, maxIter, tolFun, seedBase, useParallel)
    nGenes = size(X,2);
    assignments = zeros(nRuns, nGenes, 'uint16');
    opts = statset('MaxIter', maxIter, 'TolFun', tolFun, 'Display', 'off');

    if useParallel
        parfor r = 1:nRuns
            assignments(r,:) = single_nmf_assignment(X, K, opts, seedBase + r);
        end
    else
        for r = 1:nRuns
            assignments(r,:) = single_nmf_assignment(X, K, opts, seedBase + r);
        end
    end
end

function cl = single_nmf_assignment(X, K, opts, seed)
    rng(seed, 'twister');
    try
        [~, H] = nnmf(X, K, 'algorithm', 'mult', 'replicates', 1, 'options', opts);
    catch
        % Alternating least squares can sometimes rescue a failed multiplicative run.
        rng(seed, 'twister');
        [~, H] = nnmf(X, K, 'algorithm', 'als', 'replicates', 1, 'options', opts);
    end
    [~, clDouble] = max(H, [], 1);
    cl = uint16(clDouble);
end

function consensus = build_consensus_matrix(assignments, K)
    [nRuns, nGenes] = size(assignments);
    consensus = zeros(nGenes, nGenes, 'single');

    for r = 1:nRuns
        cl = assignments(r,:);
        for k = 1:K
            idx = find(cl == k);
            consensus(idx, idx) = consensus(idx, idx) + 1;
        end
    end

    consensus = consensus ./ single(nRuns);
    consensus(1:nGenes+1:end) = 1;
end

function [coph, order] = consensus_cophenetic_and_order(consensus)
    n = size(consensus,1);
    D = 1 - double(consensus);
    D(1:n+1:end) = 0;

    y = squareform(D, 'tovector');
    Z = linkage(y, 'average');
    coph = cophenet(Z, y);

    try
        order = optimalleaforder(Z, y);
    catch
        order = leaves_order_from_linkage(Z);
    end
end

function order = leaves_order_from_linkage(Z)
    % Fallback leaf order if optimalleaforder is unavailable.
    n = size(Z,1) + 1;
    tree = cell(2*n - 1, 1);
    for i = 1:n
        tree{i} = i;
    end
    for i = 1:size(Z,1)
        a = Z(i,1);
        b = Z(i,2);
        tree{n+i} = [tree{a}, tree{b}];
    end
    order = tree{end};
end
