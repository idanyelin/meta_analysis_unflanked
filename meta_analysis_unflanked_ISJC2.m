%% Meta analysis of unflanked validated ISJC2 events across raw isolate outputs
% This script scans raw ISJC2/ISJC tables in isolates that belong to
% relevant experiment groups for each validated unflanked event.

%% 1) User-configurable parameters
config = struct();
config.correctedISJC2MatPath = "/zdata/user-data/idan/small_projects/AmpliFinder/AmpliFinder_wrapper/20250107/output/corrected_ISJC2.mat";
config.ancestryMapXlsxPath = "/zdata/user-data/idan/small_projects/AmpliFinder/AmpliFinder_wrapper/20250107/prms/ancestry_groups.xlsx";
config.isolateOutputRoot = "/zdata/user-data/idan/small_projects/AmpliFinder/AmpliFinder_wrapper/20250107/AmpliFinderWorkspace/output";
config.testRun = true; % When true, outputs are written to output_meta_analysis_test.
config.testIso = "SRR25242877"; % Used only when testRun is true.
config.outDir = "/zdata/user-data/idan/small_projects/AmpliFinder/AmpliFinder_wrapper/find_intermediate_hemi/output_meta_analysis";
if config.testRun
    config.outDir = "/zdata/user-data/idan/small_projects/AmpliFinder/AmpliFinder_wrapper/find_intermediate_hemi/output_meta_analysis_test";
end
config.debugN = inf; % Set to a finite integer for quick dry-run debugging.

% Mapping between canonical experiment_group names and grouped experiments.
config.group_experiments = {"morbidostats","lenski","long"; ...
    ["morbidostat_sra","original_morbidostat"], ...
    ["dynamics60k","innovation","innovation_long"], ...
    ["long0","long1","long2","long3","long4"]};

% Required variables and columns.
config.requiredMatVars = ["unique_positive_inspected_ISJC2","isoList"];
config.eventColumns = ["iso","Positions_in_chromosome","all_experiment_group","final_classification"];
config.isoListColumns = ["iso","ancestry_group"];
config.ancestryColumns = ["ancestor","group"];

if ~isfolder(config.outDir)
    mkdir(config.outDir);
end

%% 2) Load source tables and validate schema
sourceData = load(config.correctedISJC2MatPath, config.requiredMatVars(1), config.requiredMatVars(2));
for iVar = 1:numel(config.requiredMatVars)
    if ~isfield(sourceData, char(config.requiredMatVars(iVar)))
        error("Missing required variable '%s' in %s.", config.requiredMatVars(iVar), config.correctedISJC2MatPath);
    end
end

unique_positive_inspected_ISJC2 = sourceData.unique_positive_inspected_ISJC2;
isoList = sourceData.isoList;
ancestryMap = readtable(config.ancestryMapXlsxPath, 'TextType', 'string');

if ~istable(unique_positive_inspected_ISJC2)
    error("'unique_positive_inspected_ISJC2' must be a table.");
end
if ~istable(isoList)
    error("'isoList' must be a table.");
end
if ~istable(ancestryMap)
    error("'ancestry_group.xlsx' must load as a table.");
end

requireColumns(unique_positive_inspected_ISJC2, config.eventColumns, "unique_positive_inspected_ISJC2");
requireColumns(isoList, config.isoListColumns, "isoList");
requireColumns(ancestryMap, config.ancestryColumns, "ancestry_group.xlsx");
validateEventPayload(unique_positive_inspected_ISJC2);

%% 3) Build isolate -> experiment_group mapping
isoMeta = isoList(:, cellstr(config.isoListColumns));
isoMeta.iso = normalizeStringVector(isoMeta.iso);
isoMeta.ancestry_group = normalizeStringVector(isoMeta.ancestry_group);

anc = ancestryMap(:, cellstr(config.ancestryColumns));
anc.ancestor = normalizeStringVector(anc.ancestor);
anc.group = normalizeStringVector(anc.group);

isoMeta.join_key = lower(strtrim(isoMeta.ancestry_group));
anc.join_key = lower(strtrim(anc.ancestor));
anc = anc(:, ["join_key","group"]);
anc = unique(anc, "rows", "stable");

isoMeta = outerjoin(isoMeta, anc, ...
    'Keys', 'join_key', ...
    'Type', 'left', ...
    'MergeKeys', true, ...
    'RightVariables', 'group');

isoMeta.experiment = isoMeta.group;
missingExperiment = strlength(strtrim(isoMeta.experiment)) == 0 | ismissing(isoMeta.experiment);
if any(missingExperiment)
    missingIso = isoMeta.iso(missingExperiment);
    missingAnc = isoMeta.ancestry_group(missingExperiment);
    nMissing = nnz(missingExperiment);
    nShow = min(nMissing, 25);
    detailLines = compose("  - isolate='%s', ancestry_group='%s'", ...
        missingIso(1:nShow), missingAnc(1:nShow));
    if nMissing > nShow
        extraLine = sprintf("  ... and %d more isolate(s).", nMissing - nShow);
    else
        extraLine = "";
    end
    warning("meta_analysis_unflanked_ISJC2:MissingExperimentMapping", ...
        "Missing experiment mapping for %d isolate(s) after joining ancestry map (%s).%sThese rows will fallback to ancestry_group as experiment before experiment_group mapping.%s%s%sCheck ancestry_group.xlsx for missing/typoed 'ancestor' values.", ...
        nMissing, ...
        config.ancestryMapXlsxPath, newline, newline, ...
        strjoin(detailLines, newline), ...
        ternaryString(strlength(extraLine) > 0, newline + extraLine + newline, newline));
end
isoMeta.experiment(missingExperiment) = isoMeta.ancestry_group(missingExperiment);
isoMeta.experiment_group = mapExperimentsToGroups(isoMeta.experiment, config.group_experiments);
isoMeta = removevars(isoMeta, ["join_key","group"]);

[groupToIsolates, isolateToGroup] = buildIsoGroupLookups(isoMeta);

%% 4) Filter candidate validated events and expand event-group rows
events = unique_positive_inspected_ISJC2;

if ismember("iso", string(events.Properties.VariableNames))
    sourceIso = normalizeStringVector(events.iso);
elseif ismember("isolate", string(events.Properties.VariableNames))
    sourceIso = normalizeStringVector(events.isolate);
else
    error("Expected either 'iso' or 'isolate' column in unique_positive_inspected_ISJC2.");
end

if config.testRun
    testMask = sourceIso == config.testIso;
    fprintf("testRun=true: filtering aggregated events to iso='%s' (%d/%d rows kept).\n", ...
        config.testIso, nnz(testMask), numel(testMask));
    events = events(testMask, :);
    sourceIso = sourceIso(testMask);
end

events.isolate = sourceIso;
events.final_classification = normalizeStringVector(events.final_classification);

isUnflanked = startsWith(lower(strtrim(events.final_classification)), "unflanked");
events = events(isUnflanked, :);

if isfinite(config.debugN)
    events = events(1:min(height(events), config.debugN), :);
end

[expandedEvents, expansionWarnings] = expandEventsForGroups(events, groupToIsolates);

%% 5) Scan relevant isolate raw tables for exact matches
scanRows = repmat(makeEmptyScanRow(), 0, 1);
for iEvent = 1:height(expandedEvents)
    leftPos = expandedEvents.event_left(iEvent);
    rightPos = expandedEvents.event_right(iEvent);
    expGroup = expandedEvents.experiment_group(iEvent);

    if isKey(groupToIsolates, char(expGroup))
        targetIsolates = groupToIsolates(char(expGroup));
    else
        targetIsolates = string.empty(0, 1);
    end

    for iIso = 1:numel(targetIsolates)
        row = scanOneIsolateForEvent( ...
            expandedEvents(iEvent, :), ...
            targetIsolates(iIso), ...
            leftPos, rightPos, ...
            config.isolateOutputRoot);
        scanRows(end + 1, 1) = row; %#ok<SAGROW>
    end
end

if isempty(scanRows)
    isolate_level_matches = struct2table(scanRows);
else
    isolate_level_matches = struct2table(scanRows, 'AsArray', true);
end

%% 6) Aggregate summaries
per_amplification_summary = summarizePerAmplification(expandedEvents, isolate_level_matches);
experiment_group_rollup = summarizeByExperimentGroup(expandedEvents, isolate_level_matches, per_amplification_summary);

%% 7) Save outputs and print run log
timestamp = string(datetime("now", "Format", "yyyyMMdd_HHmmss"));

resultMat = fullfile(config.outDir, "meta_analysis_unflanked_results.mat");
resultLongCsv = fullfile(config.outDir, "isolate_level_matches.csv");
resultPerAmpCsv = fullfile(config.outDir, "per_amplification_summary.csv");
resultRollupCsv = fullfile(config.outDir, "experiment_group_rollup.csv");

run_info = struct();
run_info.timestamp = timestamp;
run_info.n_input_events = height(unique_positive_inspected_ISJC2);
run_info.n_unflanked_events = height(events);
run_info.n_expanded_event_rows = height(expandedEvents);
run_info.total_isolate_scans_attempted = height(isolate_level_matches);
run_info.n_scan_rows_not_ok = sum(~strcmp(string(isolate_level_matches.load_status), "ok"));
run_info.n_expansion_warnings = numel(expansionWarnings);
run_info.expansion_warnings = expansionWarnings;

save(resultMat, ...
    "config", ...
    "isoMeta", ...
    "isolateToGroup", ...
    "expandedEvents", ...
    "isolate_level_matches", ...
    "per_amplification_summary", ...
    "experiment_group_rollup", ...
    "run_info");

writetable(isolate_level_matches, resultLongCsv);
writetable(per_amplification_summary, resultPerAmpCsv);
writetable(experiment_group_rollup, resultRollupCsv);

fprintf("Meta-analysis complete.\n");
fprintf("Input events: %d\n", run_info.n_input_events);
fprintf("Unflanked events retained: %d\n", run_info.n_unflanked_events);
fprintf("Expanded event-group rows: %d\n", run_info.n_expanded_event_rows);
fprintf("Total isolate scans attempted: %d\n", run_info.total_isolate_scans_attempted);
fprintf("Scans with non-ok load_status: %d\n", run_info.n_scan_rows_not_ok);
fprintf("Outputs written to: %s\n", config.outDir);

%% Local helper functions
function requireColumns(tbl, columns, tableLabel)
missingCols = columns(~ismember(columns, string(tbl.Properties.VariableNames)));
if ~isempty(missingCols)
    error("Missing required column(s) in %s: %s", tableLabel, strjoin(missingCols, ", "));
end
end

function out = normalizeStringVector(in)
if iscell(in)
    out = string(in);
elseif ischar(in)
    out = string(cellstr(in));
elseif isstring(in)
    out = in;
else
    out = string(in);
end
out = strtrim(out);
end

function out = ternaryString(cond, whenTrue, whenFalse)
if cond
    out = whenTrue;
else
    out = whenFalse;
end
end

function validateEventPayload(events)
if ~istable(events) || height(events) == 0
    return;
end

maxCheck = min(height(events), 100);
okPair = false(maxCheck, 1);
okGroup = false(maxCheck, 1);

for i = 1:maxCheck
    [~, okPair(i)] = parseBoundaryPair(events.Positions_in_chromosome(i, :));
    groups = parseGroupList(events.all_experiment_group(i));
    okGroup(i) = ~isempty(groups);
end

if ~all(okPair)
    bad = find(~okPair, 1, "first");
    error("Positions_in_chromosome is not parseable as a boundary pair for event row %d.", bad);
end
if ~all(okGroup)
    bad = find(~okGroup, 1, "first");
    error("all_experiment_group is not parseable for event row %d.", bad);
end
end

function outGroups = mapExperimentsToGroups(experiments, groupExperiments)
experiments = normalizeStringVector(experiments);
aliasMap = containers.Map("KeyType", "char", "ValueType", "char");
for i = 1:size(groupExperiments, 2)
    canonicalGroup = string(groupExperiments{1, i});
    aliases = normalizeStringVector(groupExperiments{2, i});
    for j = 1:numel(aliases)
        aliasMap(char(lower(aliases(j)))) = char(canonicalGroup);
    end
end

outGroups = strings(size(experiments));
for i = 1:numel(experiments)
    key = char(lower(experiments(i)));
    if isKey(aliasMap, key)
        outGroups(i) = string(aliasMap(key));
    else
        outGroups(i) = experiments(i);
    end
end
end

function [groupToIsolates, isolateToGroup] = buildIsoGroupLookups(isoMeta)
groupToIsolates = containers.Map("KeyType", "char", "ValueType", "any");
isolateToGroup = containers.Map("KeyType", "char", "ValueType", "char");

validIso = strlength(isoMeta.iso) > 0 & ~ismissing(isoMeta.iso);
validGroup = strlength(isoMeta.experiment_group) > 0 & ~ismissing(isoMeta.experiment_group);
keep = validIso & validGroup;
sub = isoMeta(keep, :);

for i = 1:height(sub)
    iso = sub.iso(i);
    grp = sub.experiment_group(i);
    isolateToGroup(char(iso)) = char(grp);
    if ~isKey(groupToIsolates, char(grp))
        groupToIsolates(char(grp)) = string.empty(0, 1);
    end
    groupToIsolates(char(grp)) = [groupToIsolates(char(grp)); iso];
end

groups = keys(groupToIsolates);
for i = 1:numel(groups)
    g = groups{i};
    groupToIsolates(g) = unique(groupToIsolates(g), "stable");
end
end

function [expanded, warningsOut] = expandEventsForGroups(events, groupToIsolates)
warningsOut = strings(0, 1);
rows = repmat(makeEmptyExpandedRow(), 0, 1);

for i = 1:height(events)
    sourceIso = normalizeStringVector(events.isolate(i));
    [pair, pairOk, pairMsg] = parseBoundaryPair(events.Positions_in_chromosome(i, :));
    if ~pairOk
        warningsOut(end + 1, 1) = sprintf("Skipped event row %d due to invalid Positions_in_chromosome: %s", i, pairMsg); %#ok<AGROW>
        continue;
    end

    eventGroups = parseGroupList(events.all_experiment_group(i));
    if isempty(eventGroups)
        warningsOut(end + 1, 1) = sprintf("Skipped event row %d due to empty all_experiment_group.", i); %#ok<AGROW>
        continue;
    end

    eventKey = makeEventKey(pair(1), pair(2));
    for j = 1:numel(eventGroups)
        grp = strtrim(eventGroups(j));
        nTargets = 0;
        if isKey(groupToIsolates, char(grp))
            nTargets = numel(groupToIsolates(char(grp)));
        end

        row = makeEmptyExpandedRow();
        row.event_id = i;
        row.event_key = eventKey;
        row.source_isolate = sourceIso;
        row.event_left = pair(1);
        row.event_right = pair(2);
        row.experiment_group = grp;
        row.n_relevant_isolates = nTargets;
        rows(end + 1, 1) = row; %#ok<AGROW>
    end
end

if isempty(rows)
    expanded = struct2table(rows);
else
    expanded = struct2table(rows, 'AsArray', true);
end
end

function groups = parseGroupList(valueCell)
if iscell(valueCell)
    payload = valueCell{1};
else
    payload = valueCell;
end

if isstring(payload)
    groups = payload(:);
elseif iscell(payload)
    groups = string(payload(:));
elseif ischar(payload)
    groups = string(payload);
else
    groups = string(payload);
end

groups = unique(strtrim(groups), "stable");
groups = groups(strlength(groups) > 0 & ~ismissing(groups));
end

function [pair, ok, msg] = parseBoundaryPair(raw)
ok = false;
msg = "";
pair = [nan, nan];

if isnumeric(raw) && isequal(size(raw, 2), 2)
    pair = double(raw(1, :));
elseif iscell(raw)
    candidate = raw{1};
    if isnumeric(candidate) && numel(candidate) == 2
        pair = double(candidate(:))';
    end
end

if any(isnan(pair)) || numel(pair) ~= 2
    msg = "Could not coerce event boundary pair to [left right].";
    return;
end

pair = sort(pair);
ok = true;
end

function key = makeEventKey(leftPos, rightPos)
v = sort([leftPos, rightPos]);
key = sprintf("%d_%d", int64(v(1)), int64(v(2)));
end

function row = makeEmptyExpandedRow()
row = struct( ...
    "event_id", int32(0), ...
    "event_key", "", ...
    "source_isolate", "", ...
    "event_left", nan, ...
    "event_right", nan, ...
    "experiment_group", "", ...
    "n_relevant_isolates", int32(0));
end

function row = makeEmptyScanRow()
row = struct( ...
    "event_id", int32(0), ...
    "event_key", "", ...
    "source_isolate", "", ...
    "event_left", nan, ...
    "event_right", nan, ...
    "experiment_group", "", ...
    "target_isolate", "", ...
    "isjc2_exact_match", false, ...
    "isjc_left_match", false, ...
    "isjc_right_match", false, ...
    "isjc_any_match", false, ...
    "n_isjc2_rows_matched", int32(0), ...
    "n_isjc_rows_left", int32(0), ...
    "n_isjc_rows_right", int32(0), ...
    "load_status", "", ...
    "notes", "");
end

function row = scanOneIsolateForEvent(expandedRow, targetIso, leftPos, rightPos, isolateRoot)
row = makeEmptyScanRow();
row.event_id = expandedRow.event_id;
row.event_key = expandedRow.event_key;
row.source_isolate = expandedRow.source_isolate;
row.event_left = leftPos;
row.event_right = rightPos;
row.experiment_group = expandedRow.experiment_group;
row.target_isolate = targetIso;

isolateDir = fullfile(isolateRoot, char(targetIso));
if ~isfolder(isolateDir)
    row.load_status = "missing_isolate_folder";
    row.notes = sprintf("Missing folder: %s", isolateDir);
    return;
end

isjc2Mat = fullfile(isolateDir, "ISJC2.mat");
isjcMat = fullfile(isolateDir, "ISJC.mat");

[isjc2Tbl, isjc2Status, isjc2Msg] = loadTableFromMatByColumn(isjc2Mat, "pos_Chr");
[isjcTbl, isjcStatus, isjcMsg] = loadTableFromMatByColumn(isjcMat, "pos2");

statusParts = strings(0, 1);
if isjc2Status ~= "ok"
    statusParts(end + 1, 1) = "ISJC2:" + isjc2Status; %#ok<AGROW>
end
if isjcStatus ~= "ok"
    statusParts(end + 1, 1) = "ISJC:" + isjcStatus; %#ok<AGROW>
end

if isempty(statusParts)
    row.load_status = "ok";
else
    row.load_status = strjoin(statusParts, "|");
end

noteParts = strings(0, 1);
if strlength(isjc2Msg) > 0
    noteParts(end + 1, 1) = "ISJC2: " + isjc2Msg; %#ok<AGROW>
end
if strlength(isjcMsg) > 0
    noteParts(end + 1, 1) = "ISJC: " + isjcMsg; %#ok<AGROW>
end
row.notes = strjoin(noteParts, " | ");

if isjc2Status == "ok"
    posCol = getVariableByNameInsensitive(isjc2Tbl, "pos_Chr");
    normalizedPairs = normalizePairColumn(posCol);
    if ~isempty(normalizedPairs)
        targetPair = sort([leftPos, rightPos]);
        isMatch = normalizedPairs(:, 1) == targetPair(1) & normalizedPairs(:, 2) == targetPair(2);
        row.n_isjc2_rows_matched = int32(sum(isMatch));
        row.isjc2_exact_match = row.n_isjc2_rows_matched > 0;
    end
end

if isjcStatus == "ok"
    pos2Col = getVariableByNameInsensitive(isjcTbl, "pos2");
    pos2 = normalizeNumericVector(pos2Col);
    if ~isempty(pos2)
        nLeft = sum(pos2 == leftPos);
        nRight = sum(pos2 == rightPos);
        row.n_isjc_rows_left = int32(nLeft);
        row.n_isjc_rows_right = int32(nRight);
        row.isjc_left_match = nLeft > 0;
        row.isjc_right_match = nRight > 0;
        row.isjc_any_match = row.isjc_left_match || row.isjc_right_match;
    end
end
end

function [tbl, status, msg] = loadTableFromMatByColumn(matPath, columnName)
tbl = table();
status = "ok";
msg = "";

if ~isfile(matPath)
    status = "missing_file";
    msg = "File does not exist.";
    return;
end

data = load(matPath);
names = fieldnames(data);
if isempty(names)
    status = "empty_mat";
    msg = "No variables inside MAT file.";
    return;
end

for i = 1:numel(names)
    candidate = data.(names{i});
    if istable(candidate)
        hasCol = any(strcmpi(string(candidate.Properties.VariableNames), columnName));
        if hasCol
            tbl = candidate;
            return;
        end
    end
end

status = "missing_required_column";
msg = sprintf("Could not find table variable containing column '%s'.", columnName);
end

function value = getVariableByNameInsensitive(tbl, varName)
idx = find(strcmpi(string(tbl.Properties.VariableNames), varName), 1, "first");
if isempty(idx)
    value = [];
else
    value = tbl{:, idx};
end
end

function out = normalizePairColumn(col)
out = zeros(0, 2);
if isempty(col)
    return;
end

if isnumeric(col)
    if size(col, 2) ~= 2
        return;
    end
    out = sort(double(col), 2);
    return;
end

if iscell(col)
    pairs = nan(numel(col), 2);
    for i = 1:numel(col)
        value = col{i};
        if isnumeric(value) && numel(value) == 2
            pairs(i, :) = sort(double(value(:))');
        end
    end
    keep = ~any(isnan(pairs), 2);
    out = pairs(keep, :);
end
end

function out = normalizeNumericVector(col)
if isempty(col)
    out = zeros(0, 1);
    return;
end

if isnumeric(col)
    out = double(col(:));
    return;
end

if iscell(col)
    temp = nan(numel(col), 1);
    for i = 1:numel(col)
        value = col{i};
        if isnumeric(value) && isscalar(value)
            temp(i) = double(value);
        end
    end
    out = temp(~isnan(temp));
    return;
end

out = zeros(0, 1);
end

function perAmp = summarizePerAmplification(expandedEvents, longTbl)
base = unique(expandedEvents(:, ...
    ["event_id","event_key","source_isolate","event_left","event_right","experiment_group","n_relevant_isolates"]), ...
    "rows", "stable");

if isempty(longTbl)
    perAmp = base;
    perAmp.n_isjc2_exact_match = zeros(height(base), 1);
    perAmp.n_isjc_any_match = zeros(height(base), 1);
    perAmp.n_isjc_left_match = zeros(height(base), 1);
    perAmp.n_isjc_right_match = zeros(height(base), 1);
    perAmp.n_non_ok_status = zeros(height(base), 1);
else
    [G, event_id, event_key, source_isolate, event_left, event_right, experiment_group] = findgroups( ...
        longTbl.event_id, longTbl.event_key, longTbl.source_isolate, ...
        longTbl.event_left, longTbl.event_right, longTbl.experiment_group);

    agg = table();
    agg.event_id = event_id;
    agg.event_key = event_key;
    agg.source_isolate = source_isolate;
    agg.event_left = event_left;
    agg.event_right = event_right;
    agg.experiment_group = experiment_group;
    agg.n_isjc2_exact_match = splitapply(@(x) sum(x), longTbl.isjc2_exact_match, G);
    agg.n_isjc_any_match = splitapply(@(x) sum(x), longTbl.isjc_any_match, G);
    agg.n_isjc_left_match = splitapply(@(x) sum(x), longTbl.isjc_left_match, G);
    agg.n_isjc_right_match = splitapply(@(x) sum(x), longTbl.isjc_right_match, G);
    agg.n_non_ok_status = splitapply(@(x) sum(x ~= "ok"), string(longTbl.load_status), G);

    perAmp = outerjoin(base, agg, ...
        'Keys', {'event_id','event_key','source_isolate','event_left','event_right','experiment_group'}, ...
        'Type', 'left', ...
        'MergeKeys', true);

    fillCols = ["n_isjc2_exact_match","n_isjc_any_match","n_isjc_left_match","n_isjc_right_match","n_non_ok_status"];
    for i = 1:numel(fillCols)
        c = fillCols(i);
        if ~ismember(c, string(perAmp.Properties.VariableNames))
            perAmp.(c) = zeros(height(perAmp), 1);
        else
            v = perAmp.(c);
            v(ismissing(v)) = 0;
            perAmp.(c) = v;
        end
    end
end

n = double(perAmp.n_relevant_isolates);
den = n;
den(den == 0) = nan;

perAmp.frac_isjc2_exact_match = double(perAmp.n_isjc2_exact_match) ./ den;
perAmp.frac_isjc_any_match = double(perAmp.n_isjc_any_match) ./ den;
perAmp.frac_isjc_left_match = double(perAmp.n_isjc_left_match) ./ den;
perAmp.frac_isjc_right_match = double(perAmp.n_isjc_right_match) ./ den;
perAmp.frac_non_ok_status = double(perAmp.n_non_ok_status) ./ den;
end

function rollup = summarizeByExperimentGroup(expandedEvents, longTbl, perAmp)
groups = unique(expandedEvents.experiment_group, "stable");
rollup = table(groups, 'VariableNames', {'experiment_group'});

nEvents = zeros(height(rollup), 1);
totalScans = zeros(height(rollup), 1);
nExact = zeros(height(rollup), 1);
nAny = zeros(height(rollup), 1);
nNonOk = zeros(height(rollup), 1);

for i = 1:height(rollup)
    g = rollup.experiment_group(i);
    eventMask = perAmp.experiment_group == g;
    nEvents(i) = sum(eventMask);
    totalScans(i) = sum(double(perAmp.n_relevant_isolates(eventMask)));
    nExact(i) = sum(double(perAmp.n_isjc2_exact_match(eventMask)));
    nAny(i) = sum(double(perAmp.n_isjc_any_match(eventMask)));
    nNonOk(i) = sum(double(perAmp.n_non_ok_status(eventMask)));
end

rollup.n_events_assessed = nEvents;
rollup.total_isolate_scans = totalScans;
rollup.n_isjc2_exact_match = nExact;
rollup.n_isjc_any_match = nAny;
rollup.n_non_ok_status = nNonOk;

den = rollup.total_isolate_scans;
den(den == 0) = nan;
rollup.frac_isjc2_exact_match = rollup.n_isjc2_exact_match ./ den;
rollup.frac_isjc_any_match = rollup.n_isjc_any_match ./ den;
rollup.frac_non_ok_status = rollup.n_non_ok_status ./ den;

if ~isempty(longTbl)
    [G, groupName] = findgroups(longTbl.experiment_group);
    nRows = splitapply(@numel, longTbl.target_isolate, G);
    aux = table(groupName, nRows, 'VariableNames', {'experiment_group','n_long_rows'});
    rollup = outerjoin(rollup, aux, 'Keys', 'experiment_group', 'Type', 'left', 'MergeKeys', true);
    if ismember("n_long_rows", string(rollup.Properties.VariableNames))
        rollup.n_long_rows(ismissing(rollup.n_long_rows)) = 0;
    end
else
    rollup.n_long_rows = zeros(height(rollup), 1);
end
end
