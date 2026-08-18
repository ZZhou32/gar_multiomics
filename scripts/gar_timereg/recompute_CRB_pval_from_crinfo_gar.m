% Recompute only PECA CRB_pval.txt files from the current CRInfo_gar.mat.

clear;

scriptDir = fileparts(mfilename('fullpath'));
projectRoot = fileparts(fileparts(scriptDir));
pecaRoot = fullfile(projectRoot, 'GAR_TimeReg', 'PECA-master');
dataDir = fullfile(pecaRoot, 'Data');
inputDir = fullfile(dataDir, 'input');
resultsDir = fullfile(pecaRoot, 'Results_withoutENCODE');

crInfoFile = fullfile(dataDir, 'CRInfo_gar.mat');
require_file(crInfoFile);

S_cr = load(crInfoFile);
C_TFName_all = normalize_gene_ids(S_cr.C_TFName);
CRName = normalize_gene_ids(S_cr.CRName);
CR_TF_all = double(S_cr.CR_TF);
TFS_all = double(S_cr.TFS);
TFS_all = TFS_all(:);

ctfNameListFile = fullfile(dataDir, 'CRInfo_gar.C_TFName.txt');
crNameListFile = fullfile(dataDir, 'CRInfo_gar.CRName.txt');
if exist(ctfNameListFile, 'file') == 2
    C_TFName_from_text = read_name_list(ctfNameListFile);
    if numel(C_TFName_from_text) == size(CR_TF_all, 2)
        C_TFName_all = normalize_gene_ids(C_TFName_from_text);
        fprintf('[CRB] Using CRInfo C_TFName sidecar: %s\n', ctfNameListFile);
    else
        warning('[CRB] Ignoring %s because it has %d names but CR_TF has %d columns.', ...
            ctfNameListFile, numel(C_TFName_from_text), size(CR_TF_all, 2));
    end
end
if exist(crNameListFile, 'file') == 2
    CRName_from_text = read_name_list(crNameListFile);
    if numel(CRName_from_text) == size(CR_TF_all, 1)
        CRName = normalize_gene_ids(CRName_from_text);
        fprintf('[CRB] Using CRInfo CRName sidecar: %s\n', crNameListFile);
    else
        warning('[CRB] Ignoring %s because it has %d names but CR_TF has %d rows.', ...
            crNameListFile, numel(CRName_from_text), size(CR_TF_all, 1));
    end
end

fprintf('[CRB] Loaded CRInfo_gar: %d CRs x %d TFs\n', numel(CRName), numel(C_TFName_all));

stageDirs = dir(fullfile(resultsDir, 'gar_whole_embryo_*'));
for d = 1:numel(stageDirs)
    if ~stageDirs(d).isdir
        continue;
    end

    sampleName = stageDirs(d).name;
    sampleDir = fullfile(resultsDir, sampleName);
    if exist(fullfile(sampleDir, 'openness2.bed'), 'file') ~= 2
        fprintf('[CRB] Skipping %s: no openness2.bed\n', sampleName);
        continue;
    end

    fprintf('[CRB] Recomputing %s\n', sampleName);

    opennessFile = fullfile(sampleDir, 'openness2.bed');
    fid = fopen(opennessFile);
    C = textscan(fid, '%s %f32 %f32');
    fclose(fid);
    Element_name = C{1};
    Opn = double(C{2});
    Opn(isnan(Opn)) = 0;

    corrFile = fullfile(sampleDir, 'TFTG_corr.mat');
    bindingFile = fullfile(sampleDir, 'TF_binding.mat');
    expOpnFile = fullfile(sampleDir, 'Exp_Opn.mat');
    exprFile = fullfile(inputDir, [sampleName, '.txt']);

    require_file(corrFile);
    require_file(bindingFile);
    require_file(expOpnFile);
    require_file(exprFile);

    S_corr = load(corrFile, 'TFName');
    TFName_corr = S_corr.TFName;

    S_bind = load(bindingFile);
    TFName_binding = S_bind.TFName;
    TF_binding = S_bind.TF_binding;
    if isfield(S_bind, 'Element_name')
        Element_name_prior = S_bind.Element_name;
    else
        S_exp_opn = load(expOpnFile, 'Element_name');
        Element_name_prior = S_exp_opn.Element_name;
    end

    [tf_binding_ok, tf_binding_idx] = ismember(TFName_corr, TFName_binding);
    TFName = TFName_corr(tf_binding_ok);
    TF_binding = TF_binding(tf_binding_idx(tf_binding_ok), :);

    [peak_ok, peak_idx] = ismember(Element_name, Element_name_prior);
    if sum(peak_ok) ~= length(Element_name)
        warning('[CRB] %s: %d openness elements missing from TF binding; using zero binding.', ...
            sampleName, sum(~peak_ok));
    end
    TF_binding_aligned = sparse(size(TF_binding, 1), length(Element_name));
    TF_binding_aligned(:, peak_ok) = TF_binding(:, peak_idx(peak_ok));
    TF_binding = TF_binding_aligned;

    fid = fopen(exprFile);
    E = textscan(fid, '%s %f32');
    fclose(fid);
    Symbol_norm = normalize_gene_ids(E{1});
    G = double(E{2});

    TFName_norm = normalize_gene_ids(TFName);
    [tf_ok, tf_idx] = ismember(C_TFName_all, TFName_norm);
    if sum(tf_ok) == 0
        error('[CRB] %s: no CRInfo TFs overlap TF_binding/TFTG TFs.', sampleName);
    end

    C_TFName = C_TFName_all(tf_ok);
    TFS = TFS_all(tf_ok);
    CR_TF = CR_TF_all(:, tf_ok);
    tf_idx = tf_idx(tf_ok);

    C_TFExp = zeros(length(C_TFName), 1);
    [expr_ok, expr_idx] = ismember(C_TFName, Symbol_norm);
    C_TFExp(expr_ok, :) = log2(1 + G(expr_idx(expr_ok), :));

    TFBO = ( ...
        repmat(C_TFExp, 1, length(Opn)) .* ...
        repmat(C_TFExp ./ TFS, 1, length(Opn)) .* ...
        TF_binding(tf_idx, :) .* ...
        repmat(Opn', length(C_TFName), 1) ...
    ) .^ 0.25;

    CRB = -30.4395 + 0.8759 * CR_TF * TFBO;
    CRB_P = 1 - exp(CRB') ./ (1 + exp(CRB'));

    outFile = fullfile(sampleDir, 'CRB_pval.txt');
    tmpFile = fullfile(sampleDir, 'CRB_pval.new.txt');
    fid = fopen(tmpFile, 'wt');
    fprintf(fid, 'region');
    for i = 1:numel(CRName)
        fprintf(fid, '\t%s', CRName{i});
    end
    fprintf(fid, '\n');

    for i = 1:length(Element_name)
        fprintf(fid, '%s', Element_name{i});
        fprintf(fid, '\t%.5g', CRB_P(i, :));
        fprintf(fid, '\n');
    end
    fclose(fid);

    movefile(tmpFile, outFile, 'f');
    fprintf('[CRB] Wrote %s (%d regions x %d CRs)\n', outFile, length(Element_name), numel(CRName));
end

fprintf('[CRB] Done.\n');

function require_file(path)
    if exist(path, 'file') ~= 2
        error('Missing required file: %s', path);
    end
end

function names = read_name_list(path)
    fid = fopen(path);
    C = textscan(fid, '%s', 'Delimiter', '\n', 'Whitespace', '');
    fclose(fid);
    names = C{1};
end

function ids_norm = normalize_gene_ids(ids)
    if ischar(ids)
        ids = cellstr(ids);
    elseif isstring(ids)
        ids = cellstr(ids);
    end

    ids = ids(:);
    ids_norm = cell(size(ids));

    for i = 1:numel(ids)
        token = coerce_text_scalar(ids{i});
        sep = strfind(token, '|');
        if ~isempty(sep)
            token = token(1:sep(1)-1);
        end
        ids_norm{i} = strtrim(token);
    end
end

function token = coerce_text_scalar(value)
    while iscell(value)
        if isempty(value)
            token = '';
            return;
        end
        value = value{1};
    end

    if isstring(value)
        if isempty(value)
            token = '';
        else
            token = char(value(1));
        end
    elseif ischar(value)
        token = value;
    else
        token = char(string(value));
    end

    if ischar(token) && ndims(token) > 2
        token = reshape(token, 1, []);
    elseif ischar(token) && size(token, 1) > 1
        token = reshape(token.', 1, []);
    end

    token = strtrim(token);
end
