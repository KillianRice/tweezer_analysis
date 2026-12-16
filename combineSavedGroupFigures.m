% combineSavedGroupFigures.m
% Arrange saved crossSection.m .fig files by optical wavenumber.
% Left: raw 408 On/Off counts. Right: averaged ln(Off/On) and linear fit.
% Copies existing axes/graphics; no data analysis or fitting is repeated.
% Save the original figures with savefig (not PNG, JPG, or PDF).

%% User settings
figureFolder = '';             % '' opens a folder selection dialog
groupsPerPage = 3;              % number of raw/fit pairs per summary figure
showRawLegend = false;         % true: show every original raw trace label
saveCombinedFigures = false;    % true: save summary pages as .fig files

%% Find the saved figures
if isempty(figureFolder)
    figureFolder = uigetdir(pwd, 'Select folder containing saved .fig files');
    if isequal(figureFolder, 0), return; end
end
if ~isfolder(figureFolder)
    error('The specified figure folder does not exist.');
end
if ~isscalar(groupsPerPage) || ~isfinite(groupsPerPage) || ...
        groupsPerPage < 1 || groupsPerPage ~= fix(groupsPerPage)
    error('groupsPerPage must be a positive integer.');
end

files = dir(fullfile(figureFolder, '*.fig'));
if isempty(files), error('No .fig files found in the selected folder.'); end

% Read the original figure Name (or axes title if the Name was changed).
% Match BOTH the wavenumber and group label so that different powers at
% nearly identical wavenumbers are never intentionally mixed.
records = struct('path', {}, 'kind', {}, 'wave', {}, 'setting', {}, 'key', {});
for k = 1:numel(files)
    path = fullfile(figureFolder, files(k).name);
    try
        info = readGroupFigure(path);
        if ~isempty(info)
            records(end+1) = info; %#ok<SAGROW>
        end
    catch ME
        warning('Skipping %s: %s', files(k).name, ME.message);
    end
end
if isempty(records)
    error('No raw-count or logarithmic-fit figures from crossSection.m were recognized.');
end

%% Match raw and log figures and sort by increasing wavenumber
keys = unique({records.key}, 'stable');
pairs = struct('wave', {}, 'setting', {}, 'rawPath', {}, 'logPath', {});
for k = 1:numel(keys)
    same = strcmp({records.key}, keys{k});
    raw = find(same & strcmp({records.kind}, 'raw'));
    logFit = find(same & strcmp({records.kind}, 'log'));
    if numel(raw) ~= 1 || numel(logFit) ~= 1
        warning('Skipping group %s: found %d raw and %d log figures; need exactly one of each.', ...
            keys{k}, numel(raw), numel(logFit));
        continue;
    end
    pairs(end+1) = struct('wave', records(raw).wave, ... %#ok<SAGROW>
        'setting', records(raw).setting, 'rawPath', records(raw).path, ...
        'logPath', records(logFit).path);
end
if isempty(pairs)
    error('No complete raw-count/log-fit figure pairs found. Save both figures for each group.');
end
[~, order] = sort([pairs.wave], 'ascend');
pairs = pairs(order);

%% Assemble the summary pages
numGroups = numel(pairs);
numPages = ceil(numGroups/groupsPerPage);
summaryFigures = gobjects(numPages,1);
fprintf('\nFound %d complete groups; creating %d summary page(s).\n', numGroups, numPages);

for page = 1:numPages
    first = (page-1)*groupsPerPage + 1;
    last = min(page*groupsPerPage, numGroups);
    rows = last-first+1;
    fig = figure('Name', sprintf('Combined 408 analysis - page %d of %d', page, numPages), ...
        'NumberTitle', 'off', 'Color', 'w', 'Units', 'normalized', ...
        'Position', [0.05 0.06 0.9 0.85], 'PaperPositionMode', 'auto');
    summaryFigures(page) = fig;

    annotation(fig, 'textbox', [0.05 0.95 0.90 0.045], ...
        'String', sprintf('408 On/Off analysis | Page %d of %d', page, numPages), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'EdgeColor', 'none', 'FontSize', 14, 'FontWeight', 'bold');

    % Use the same panel height on the last page as on the other pages.
    % Each row contains one wavenumber/power group.
    rowHeight = 0.88 / groupsPerPage;
    for row = 1:rows
        p = pairs(first+row-1);
        top = 0.93 - (row-1)*rowHeight;
        bottom = top - rowHeight;
        y = bottom + 0.20*rowHeight;
        h = 0.57*rowHeight;
        rawPosition = [0.085 y 0.38 h];
        logPosition = [0.585 y 0.38 h];
        groupLabel = sprintf('%.5f cm^{-1} | %s', p.wave, p.setting);

        % Copy the raw counts axes, including all raw repetitions.
        rawAx = copySavedAxes(p.rawPath, 'raw', fig, rawPosition, showRawLegend);
        if showRawLegend
            title(rawAx, {groupLabel, 'Raw counts'}, 'Interpreter', 'tex');
        else
            title(rawAx, {groupLabel, 'Raw counts: solid Off, dashed On'}, 'Interpreter', 'tex');
        end

        % Copy only the averaged natural-log fit panel (not individual logs).
        % Original fit legend is reconstructed from each curve's DisplayName.
        logAx = copySavedAxes(p.logPath, 'log', fig, logPosition, true);
        title(logAx, {groupLabel, 'Mean logarithmic loss and linear fit'}, 'Interpreter', 'tex');

        fprintf('Page %d, row %d: %.5f cm^-1 | %s\n', page, row, p.wave, p.setting);
    end
    if saveCombinedFigures
        outFolder = fullfile(figureFolder, 'CombinedFigures');
        if ~isfolder(outFolder), mkdir(outFolder); end
        savefig(fig, fullfile(outFolder, sprintf('Combined_408_page_%02d.fig', page)));
    end
end

%% Local functions
function info = readGroupFigure(path)
    fig = openfig(path, 'new', 'invisible');
    cleanup = onCleanup(@() close(fig)); %#ok<NASGU>
    info = [];

    % Name used in crossSection.m, independent of the disk filename.
    name = get(fig, 'Name');
    tok = regexp(name, '^(Raw data|Log loss) at ([0-9]+(?:\.[0-9]+)?) cm\^-1,\s*(.+)$', 'tokens', 'once');
    if ~isempty(tok)
        if strcmp(tok{1}, 'Raw data'), kind = 'raw'; else, kind = 'log'; end
        wave = str2double(tok{2});
        setting = strtrim(tok{3});
        % Ensure the required axes really exists before registering it.
        if isempty(selectAxes(fig, kind)), return; end
    else
        % Fallback if the original figure Name was changed when saving.
        if ~isempty(selectAxes(fig, 'raw'))
            kind = 'raw';
        elseif ~isempty(selectAxes(fig, 'log'))
            kind = 'log';
        else
            return;  % e.g. final spectra or previously combined pages
        end
        allAx = findall(fig, 'Type', 'axes');
        tok = [];
        for j = 1:numel(allAx)
            t = string(allAx(j).Title.String);
            if isempty(t), continue; end
            % The first line of the raw / individual-log title contains
            % wavenumber and setting, before ': raw counts' or ': N pairs'.
            tok = regexp(char(t(1)), ...
                '^\s*([0-9]+(?:\.[0-9]+)?)\s*cm\^\{-1\},\s*(.+?):\s*(?:raw counts|[0-9]+ pairs)\s*$', ...
                'tokens', 'once');
            if ~isempty(tok), break; end
        end
        if isempty(tok), return; end
        wave = str2double(tok{1});
        setting = strtrim(tok{2});
    end
    if ~isfinite(wave) || isempty(setting), return; end
    info = struct('path', path, 'kind', kind, 'wave', wave, ...
        'setting', setting, 'key', sprintf('%.5f | %s', wave, setting));
end

function ax = selectAxes(fig, kind)
    % Identify panels by the labels in the supplied crossSection.m.
    allAx = findall(fig, 'Type', 'axes');
    matches = gobjects(0,1);
    for k = 1:numel(allAx)
        a = allAx(k);
        yLabel = strjoin(string(a.YLabel.String), ' ');
        titleText = lower(strjoin(string(a.Title.String), ' '));
        if strcmp(kind, 'raw')
            selected = contains(yLabel, 'Total MCS Counts');
        else
            selected = contains(yLabel, 'ln(408 Off / 408 On)') && ...
                contains(titleText, 'mean logarithmic') && contains(titleText, 'fit');
        end
        if selected, matches(end+1,1) = a; end %#ok<AGROW>
    end
    % Do not accidentally select one of several panels from a summary.
    ax = [];
    if numel(matches) == 1, ax = matches(1); end
end

function ax = copySavedAxes(path, kind, targetFig, pos, showLegend)
    sourceFig = openfig(path, 'new', 'invisible');
    cleanup = onCleanup(@() close(sourceFig)); %#ok<NASGU>
    sourceAx = selectAxes(sourceFig, kind);
    if isempty(sourceAx), error('Required panel not found in %s.', path); end

    % Copy axes and all plotted children: preserves original numerical
    % X/Y data, error bars, line styles, scales, labels, and fit curve.
    ax = copyobj(sourceAx, targetFig);
    ax.Units = 'normalized';
    ax.FontSize = 9;
    ax.Title.FontSize = 10;
    ax.XLabel.FontSize = 9;
    ax.YLabel.FontSize = 9;
    if isprop(ax, 'PositionConstraint'), ax.PositionConstraint = 'innerposition'; end
    ax.Position = pos;

    % Legends are separate graphics objects; recreate them from the saved
    % named curves. Exclude auxiliary error bars with HandleVisibility off.
    if showLegend
        children = flipud(ax.Children(:));
        handles = gobjects(0,1);
        labels = {};
        for k = 1:numel(children)
            c = children(k);
            if isprop(c, 'DisplayName') && isprop(c, 'HandleVisibility') && ...
                    strcmp(c.HandleVisibility, 'on') && ~isempty(c.DisplayName)
                handles(end+1,1) = c; %#ok<AGROW>
                labels{end+1} = c.DisplayName; %#ok<AGROW>
            end
        end
        if ~isempty(handles)
            lgd = legend(ax, handles, labels, 'Location', 'best', ...
                'FontSize', 8, 'Interpreter', 'tex');
            lgd.AutoUpdate = 'off';
            if strcmp(kind, 'raw') && isprop(lgd, 'NumColumns')
                lgd.NumColumns = min(3, numel(handles));
            end
        end
    end
    ax.Position = pos;
end
