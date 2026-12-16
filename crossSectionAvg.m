function output = crossSectionAvg(analyVar, indivDataset, avgDataset)

    % OnOffAnalysis_wavenumber_cross_section_408nm_zero_intercept.m
    % Pair 408 On/Off scans by timestamp and optional ScanID, sort by time,
    % group by ScanID, AIVAC and filename/run (or measured wavenumber),
    % average ratios, fit and plot spectra.
    % Manual measured ON-state power (mW) is converted to flat-top intensity (W/cm^2).
    % Optional cross section (cm^2): sigma = differential loss rate * photon energy / intensity.
    % Time is the actual pulse-on duration, so no extra duty-cycle or pulse-time
    % factor is applied to the fitted rate. The power must be the ON-state power.
    % Input time is in ms; plot and fit time in us; wavenumber is in cm^-1.
    % Logarithmic group fits are constrained to y = a*x (zero intercept).
    
    %% User settings
    wavenumberTolerance = 0.2;       % cm^-1: maximum span of pair means in a group
    validWavemeterRange_cm1 = [12255, 12268]; % raw (pre-doubling) readings; Dec10 scans extend below 12258
    groupByFilename = false;          % true: group by filename rather than wavemeter; pool valid readings
                                     % false: original wavenumber-based grouping and pair checks
    separateAcquisitionRuns = false;  % true: include first 6 timestamp digits in filename group
                                     % false: group by descriptive name alone (only if unique per setting)
    timeTolerance = 1e-9;           % ms: absolute tolerance for matching times
    minRepeatsForFit = 2;            % minimum valid repetitions at a fitted time
    fitTimeWindow_us = [-Inf, Inf];  % change to e.g. [0, 10] for a restricted fit
    plotRawFigures = true;          % true: also plot raw counts and raw ratio fits
    saveResults = true;             % true: save MAT and CSV outputs in output folder
    plotCrossSectionSpectrum = true; % true: also plot effective 408 loss cross section
    fitLorentzianSpectrum = true;   % true: overlay a Lorentzian on each final spectrum
    plotByScanID = false;             % true: separate scans and overlay spectra by ScanID
                                     % false: original AIVAC/power grouping and plots
    plotCalibratedPowerMode = true;   % true: plot only groups with measured power
                                     %       rate legend: mW; cross section: W/cm^2
                                     % false: original AIVAC-based plots
    
    
    % Optional: report the input filenames contributing to each group's fit.
    printGroupFileNames = true;      % true: print On/Off scan filenames
    fileNameGroupIDs = [];           % []: all plotted groups with a finite loss rate
                                     % e.g. [1 4]: explicitly report those group IDs
    printEveryTimePointFile = false; % true: also print every time-point MCS filename
                                     % and its inclusion in the logarithmic fit
    
    %% Photon energy calibration
    % The supplied wavemeter readings are near 12258 cm^-1 (~816 nm).
    % Assuming the 408 nm beam is the frequency-doubled light, use 2.
    % Set to 1 if future wavemeter values already describe the light at the atoms.
    frequencyMultiplier = 2;
    h_Js = 6.62607015e-34;          % Planck constant, J s (exact)
    c_m_s = 299792458;              % Speed of light, m/s (exact)
    if ~isscalar(frequencyMultiplier) || ~isfinite(frequencyMultiplier) || frequencyMultiplier <= 0
        error('frequencyMultiplier must be a positive finite scalar.');
    end
    if ~isnumeric(validWavemeterRange_cm1) || ~isreal(validWavemeterRange_cm1) || ...
            numel(validWavemeterRange_cm1) ~= 2 || any(~isfinite(validWavemeterRange_cm1(:))) || ...
            validWavemeterRange_cm1(1) <= 0 || validWavemeterRange_cm1(1) > validWavemeterRange_cm1(2)
        error('validWavemeterRange_cm1 must be two positive finite limits in ascending order.');
    end
    validOpticalRange_cm1 = frequencyMultiplier * validWavemeterRange_cm1;
    
    %% Manual laser power calibration (edit this section)
    beamDiameter_um = 500;           % FULL diameter of the assumed flat-top beam
    beamArea_cm2 = pi * (beamDiameter_um * 1e-4 / 2)^2;
    
    % Enter measured 408-On powers in mW, measured at the interaction region
    % while the light is ON (or corrected for duty cycle before entry).
    % Do NOT enter cycle-averaged powers unless corrected to ON-state power.
    % NaN means not yet entered, not zero.
    % Add rows for new AIVAC settings. These are defaults across wavenumbers.
    PowerCalibration = array2table([ ...
        0.60, NaN; ...
        0.70, NaN; ...
        0.71, NaN; ...
        1.00, NaN; ...
        2.20, NaN; ...
        9.80, NaN; ...
        9.90, NaN; ...
       10.00, NaN], 'VariableNames', {'AIVAC', 'Power_mW'});
    
    % OPTIONAL: if the measured power differs between wavenumber groups with
    % the same AIVAC, override the default for a particular group here.
    % Use ANY complete pair timestamp belonging to that group (see PowerEntryGuide).
    % Keep timestamps as strings to preserve leading zeros. One row per group.
    % Measured group-specific powers (mW), as entered in the supplied script.
    % GroupPowerOverrides = table( ...
    %     ["17205300001";...
    %     "17514000001";...
    %     "20032100001";...
    %     "22392100001";...
    %     "23041000001"; ...
    %     "00265600001";...
    %     "01064200001"; ...
    %     "01542000001"; ...
    %     "02425300001"], ...
    %     [1.28;...
    %     11.73;...
    %     1.39;...
    %     3.52;...
    %     1.23; ...
    %     1.23; ...
    %     2.33; ...
    %     2.0; ...
    %     2.26], ...
    %     'VariableNames', {'Timestamp', 'Power_mW'});

    %GroupPowerOverrides = table( ...
    %["15362400001";...
    %"15513500001";...
    %"16084600001";...
    %"16551500001";...
    %"17543100001";...
    %"18141100001";...
    %"19025500001";...
    %"22345600001";...
    %"23000700001";...
    %"23334102001";...
    %"00195601001";...
    %"01032700001";...
    %"01395100001"], ...
    %[3.9;...
    %3.9;...
    %2.37;...
    %8.6;...
    %9.62;...
    %4.4;...
    %8.5;...
    %26.2;...
    %2.8;...
    %2.75;...
    %1.45;...
    %20.2;...
    %1.28], ...
    %'VariableNames', {'Timestamp', 'Power_mW'});

    % GroupPowerOverrides = table( ...
    % ["00065600001"; ...
    %  "00521604001"; ...
    %  "00403504001"; ...
    %  "23343104001"; ...
    %  "23082104001"; ...
    %  "00222700001"; ...
    %  "01313204001"; ...
    %  "02043300001"; ...
    %  "01192103001"; ...
    %  "01454200001"], ...
    % [14.136; ...
    %   13.71; ...
    %   6.156; ...
    %   6.786; ...
    %   1.564; ...
    %   1.284; ...
    %   1.788; ...
    %   3.916; ...
    %  13.576; ...
    %  10.356], ...
    % 'VariableNames', {'Timestamp', 'Power_mW'});

    GroupPowerOverrides = table( ...
       ["15280200001";...
       "16222000001";...
       "18150100001";...
       "18342200001";...
       "18463000001";...
       "19175700001";...
       "19360600001"],...
       [2.9;...
       3.57;...
       3.57;...
       5.32;...
       1.96;...
       7.12;...
       1.88],...
       'VariableNames', {'Timestamp', 'Power_mW'});




    % OPTIONAL: specify ScanID for EACH override if timestamps repeat across
    % days/scans. Use the actual IDs from analyVar.ScanIDVarAtom, for example:
    % GroupPowerOverrides.ScanID = [1; 1; 2; 2];
    % Without this column, timestamps must identify only one analyzed group.
    
    % Validate the calibration. A missing power does not prevent a raw fit.
    if ~isscalar(beamDiameter_um) || ~isfinite(beamDiameter_um) || beamDiameter_um <= 0
        error('Beam diameter must be a positive finite number in micrometers.');
    end
    if any(~isfinite(PowerCalibration.AIVAC)) || ...
            numel(unique(PowerCalibration.AIVAC)) ~= height(PowerCalibration) || ...
            any(~isnan(PowerCalibration.Power_mW) & ...
            (~isfinite(PowerCalibration.Power_mW) | PowerCalibration.Power_mW < 0))
        error('PowerCalibration must contain unique finite AIVAC values and nonnegative powers or NaN.');
    end
    if any(ismissing(GroupPowerOverrides.Timestamp)) || ...
            any(strlength(GroupPowerOverrides.Timestamp) == 0) || ...
            any(~isfinite(GroupPowerOverrides.Power_mW) | GroupPowerOverrides.Power_mW < 0)
        error('GroupPowerOverrides must contain valid timestamps and finite nonnegative powers.');
    end
    % Optional ScanID-specific overrides disambiguate repeated timestamps.
    useScanPowerOverrides = plotByScanID && ...
        any(strcmp('ScanID', GroupPowerOverrides.Properties.VariableNames));
    if useScanPowerOverrides
        overrideScanIDs = GroupPowerOverrides.ScanID;
        if ~isnumeric(overrideScanIDs) || ~isreal(overrideScanIDs) || ...
                size(overrideScanIDs,2) ~= 1 || any(~isfinite(overrideScanIDs))
            error('GroupPowerOverrides.ScanID must contain one finite numeric ID per row.');
        end
        if height(unique(GroupPowerOverrides(:, {'Timestamp','ScanID'}))) ~= height(GroupPowerOverrides)
            error('GroupPowerOverrides must have unique (Timestamp, ScanID) combinations.');
        end
    elseif numel(unique(GroupPowerOverrides.Timestamp)) ~= height(GroupPowerOverrides)
        error('Power override timestamps must be unique, or specify ScanID in ScanID mode.');
    end
    PowerCalibration.Intensity_Wcm2 = PowerCalibration.Power_mW * 1e-3 / beamArea_cm2;
    fprintf('Flat-top beam diameter: %.6g um; area: %.9g cm^2.\n', ...
        beamDiameter_um, beamArea_cm2);
    
    %% Select input data
    
    indivDataset =indivDataset;

    numDatasets = numel(indivDataset);
    if numDatasets == 0
        error('The input contains no individual datasets.');
    end
    if ~isscalar(wavenumberTolerance) || ~isfinite(wavenumberTolerance) || wavenumberTolerance < 0 || ...
            ~isscalar(timeTolerance) || ~isfinite(timeTolerance) || timeTolerance <= 0 || ...
            ~isscalar(minRepeatsForFit) || ~isfinite(minRepeatsForFit) || ...
            minRepeatsForFit < 1 || mod(minRepeatsForFit, 1) ~= 0 || ...
            numel(fitTimeWindow_us) ~= 2 || any(isnan(fitTimeWindow_us)) || ...
            fitTimeWindow_us(1) > fitTimeWindow_us(2)
        error('Check the analysis settings at the top of the script.');
    end
    
    %% Read the ScanID for each individual dataset
    % ScanIDVarAtom is indexed in the same order as indivDataset.
    % Use a single synthetic ID (0) in legacy mode so its grouping is unchanged.
    datasetScanIDs = zeros(numDatasets,1);
    if plotByScanID
        if ~isfield(analyVar, 'ScanIDVarAtom')
            error('ScanID mode requires analyVar.ScanIDVarAtom.');
        end
        scanIDsInput = analyVar.ScanIDVarAtom;
        if ~isnumeric(scanIDsInput) || ~isreal(scanIDsInput) || ...
                ~isvector(scanIDsInput) || numel(scanIDsInput) ~= numDatasets || ...
                any(~isfinite(scanIDsInput(:)))
            error('ScanIDVarAtom must contain one finite numeric ScanID per indivDataset entry.');
        end
        datasetScanIDs = double(scanIDsInput(:));
        fprintf('ScanID mode: %d distinct ScanID(s).\n', numel(unique(datasetScanIDs)));
    end

    %% Identify complete On/Off pairs by exact timestamp and ScanID
    fileNames = strings(numDatasets, 1);
    timestamps = strings(numDatasets, 1);
    isOn = false(numDatasets, 1);
    isOff = false(numDatasets, 1);
    datasetGroupNames = strings(numDatasets,1);
    datasetRunIDs = strings(numDatasets,1);
    for i = 1:numDatasets
        fileNames(i) = string(indivDataset{i}.fileAtom{1});
        if strlength(fileNames(i)) < 11
            error('Filename %d is too short to contain an 11-character timestamp.', i);
        end
        timestamps(i) = extractAfter(fileNames(i), strlength(fileNames(i)) - 11);
        isOn(i) = contains(fileNames(i), '408On');
        isOff(i) = contains(fileNames(i), '408Off');
        if groupByFilename
            % Keep experimental description (including any nominal frequency),
            % remove only On/Off, repetition number and per-file suffix.
            nameTokens = regexp(char(fileNames(i)), ...
                '^(.*)-408(?:On|Off)-rep-[^_]+_([0-9]{6})[0-9]{5}$', ...
                'tokens', 'once');
            if isempty(nameTokens)
                error('Cannot identify filename group for dataset %d: %s', ...
                    i, char(fileNames(i)));
            end
            datasetGroupNames(i) = string(nameTokens{1});
            datasetRunIDs(i) = string(nameTokens{2});
        end
    end
    % Match exact pair timestamps within ScanID and descriptive filename.
    % In legacy mode datasetGroupNames is empty for every dataset.
    uniquePairKeys = unique(table(datasetScanIDs, timestamps, datasetGroupNames), 'stable');
    
    pairTemplate = struct('name', '', 'timestamp', '', 'ScanID', NaN, 'onIndex', [], ...
        'offIndex', [], 'time', [], 'OnsfiIntegral', [], 'OffsfiIntegral', [], ...
        'lossRatio', [], 'loglossRatio', [], 'wavenumberOn', [], ...
        'wavenumberOff', [], 'meanWavenumberOn', NaN, 'meanWavenumberOff', NaN, ...
        'wavenumber', NaN, 'wavenumberSpan', NaN, 'power', NaN, ...
        'AIVACLabel', '', 'AIVAC', NaN, 'power_mW', NaN, ...
        'intensity_Wcm2', NaN, 'powerSource', '', 'groupID', NaN, ...
        'dataOn', [], 'dataOff', [], 'groupName', '', 'runID', '', ...
        'validWaveOn', [], 'validWaveOff', [], 'groupWavenumber', NaN);
    OnOffData = repmat(pairTemplate, 0, 1);
    SkippedPairs = struct('timestamp', {}, 'ScanID', {}, 'reason', {}, 'datasetIndices', {});
    
    for k = 1:height(uniquePairKeys)
        timestamp = uniquePairKeys.timestamps(k);
        pairScanID = uniquePairKeys.datasetScanIDs(k);
        matched = find(timestamps == timestamp & datasetScanIDs == pairScanID & ...
            datasetGroupNames == uniquePairKeys.datasetGroupNames(k));
        onIndex = matched(isOn(matched) & ~isOff(matched));
        offIndex = matched(isOff(matched) & ~isOn(matched));
        if numel(matched) ~= 2 || numel(onIndex) ~= 1 || numel(offIndex) ~= 1
            reason = sprintf('Expected one On and one Off; found %d On, %d Off, %d total.', ...
                numel(onIndex), numel(offIndex), numel(matched));
            SkippedPairs(end+1) = struct('timestamp', char(timestamp), ...
                'ScanID', pairScanID, 'reason', reason, 'datasetIndices', matched); %#ok<SAGROW>
            warning('Skipping ScanID %.15g, timestamp %s: %s', pairScanID, char(timestamp), reason);
            continue;
        end
    
        % Parse and verify the AIVAC setting from both filenames. Do not mix
        % different or unknown settings. Numeric 1 and 1.0 are equivalent.
        [aivacOn, aivacLabel] = readAIVAC(fileNames(onIndex));
        [aivacOff, ~] = readAIVAC(fileNames(offIndex));
        if ~isfinite(aivacOn) || ~isfinite(aivacOff) || aivacOn ~= aivacOff
            reason = 'Missing, ambiguous, or mismatched AIVAC settings in On/Off filenames.';
            SkippedPairs(end+1) = struct('timestamp', char(timestamp), ...
                'ScanID', pairScanID, 'reason', reason, 'datasetIndices', matched); %#ok<SAGROW>
            warning('Skipping ScanID %.15g, timestamp %s: %s', pairScanID, char(timestamp), reason);
            continue;
        end
    
        % Sort all time-dependent fields separately in each scan.
        dataOn = sortDatasetByTime(indivDataset{onIndex});
        dataOff = sortDatasetByTime(indivDataset{offIndex});
        timeOn = double(dataOn.imagevcoAtom(:));
        timeOff = double(dataOff.imagevcoAtom(:));
        countsOn = double(dataOn.sfiIntegral(:));
        countsOff = double(dataOff.sfiIntegral(:));
        % Wavenumber multiplied by 2 since the recorded wavenumber is
        % before it's doubled
        waveOn = double(dataOn.wavemeterBack(:)).*frequencyMultiplier;
        waveOff = double(dataOff.wavemeterBack(:)).*frequencyMultiplier;
    
        % Within a pair the complete time vectors must agree; do not guess
        % which On and Off measurements correspond if a scan is incomplete.
        reason = '';
        if isempty(timeOn) || numel(timeOn) ~= numel(timeOff)
            reason = 'Empty or unequal On/Off time vectors.';
        elseif any(~isfinite(timeOn)) || any(~isfinite(timeOff))
            reason = 'Nonfinite time values.';
        elseif any(diff(timeOn) <= timeTolerance) || any(diff(timeOff) <= timeTolerance)
            reason = 'Duplicate or indistinguishable measurement times.';
        elseif any(abs(timeOn - timeOff) > timeTolerance)
            reason = sprintf('On/Off time mismatch: maximum difference %.12g ms.', ...
                max(abs(timeOn - timeOff)));
        elseif numel(countsOn) ~= numel(timeOn) || numel(countsOff) ~= numel(timeOff)
            reason = 'Count vector length does not match time vector.';
        end
    
        % Reject incorrect wavemeter readings without removing count/time data.
        % waveOn and waveOff are already frequency multiplied, so use the
        % corresponding optical range. The original readings remain saved.
        validWaveOn = waveOn(isfinite(waveOn) & ...
            waveOn >= validOpticalRange_cm1(1) & ...
            waveOn <= validOpticalRange_cm1(2));
        validWaveOff = waveOff(isfinite(waveOff) & ...
            waveOff >= validOpticalRange_cm1(1) & ...
            waveOff <= validOpticalRange_cm1(2));

        nRejectedOn = numel(waveOn) - numel(validWaveOn);
        nRejectedOff = numel(waveOff) - numel(validWaveOff);
        if nRejectedOn > 0 || nRejectedOff > 0
            warning(['ScanID %.15g, timestamp %s: excluded %d/%d On and %d/%d Off ' ...
                'wavemeter readings from wavenumber statistics.'], ...
                pairScanID, char(timestamp), nRejectedOn, numel(waveOn), ...
                nRejectedOff, numel(waveOff));
        end

        % In filename mode, missing wavenumbers do NOT invalidate counts.
        % Individual scan means are retained for diagnostics (NaN if missing).
        meanWaveOn = mean(validWaveOn);
        meanWaveOff = mean(validWaveOff);
        if isempty(reason)
            if groupByFilename
                if isempty(validWaveOn) || isempty(validWaveOff)
                    warning(['ScanID %.15g, timestamp %s: one or both scans have no ' ...
                        'valid wavemeter readings; keeping counts for filename group.'], ...
                        pairScanID, char(timestamp));
                elseif abs(meanWaveOn - meanWaveOff) > wavenumberTolerance
                    warning(['ScanID %.15g, timestamp %s: valid On/Off means differ ' ...
                        'by more than tolerance; check group wavemeter readings.'], ...
                        pairScanID, char(timestamp));
                end
            else
                % Original wavenumber-based mode still requires both scans.
                if isempty(validWaveOn) || isempty(validWaveOff)
                    reason = 'No in-range wavemeter readings in at least one On/Off scan.';
                elseif abs(meanWaveOn - meanWaveOff) > wavenumberTolerance
                    reason = 'On/Off mean wavenumbers differ by more than the grouping tolerance.';
                end
            end
        end
        if ~isempty(reason)
            SkippedPairs(end+1) = struct('timestamp', char(timestamp), ...
                'ScanID', pairScanID, 'reason', reason, 'datasetIndices', matched); %#ok<SAGROW>
            warning('Skipping ScanID %.15g, timestamp %s: %s', pairScanID, char(timestamp), reason);
            continue;
        end
    
        % Convert counts to double BEFORE division. Never take log(0).
        lossRatio = countsOff ./ countsOn;
        invalid = ~isfinite(countsOn) | ~isfinite(countsOff) | ...
            countsOn <= 0 | countsOff < 0 | ~isfinite(lossRatio);
        lossRatio(invalid) = NaN;
        loglossRatio = NaN(size(lossRatio));
        valid = isfinite(lossRatio) & lossRatio > 0;
        loglossRatio(valid) = log(lossRatio(valid));
    
        p = pairTemplate;
        p.name = char(fileNames(offIndex));
        p.timestamp = char(timestamp);
        p.ScanID = pairScanID;
        p.onIndex = onIndex;
        p.offIndex = offIndex;
        p.time = timeOn;                     % ms
        p.OnsfiIntegral = countsOn;
        p.OffsfiIntegral = countsOff;
        p.lossRatio = lossRatio;
        p.loglossRatio = loglossRatio;
        p.wavenumberOn = waveOn;
        p.wavenumberOff = waveOff;
        p.meanWavenumberOn = meanWaveOn;
        p.meanWavenumberOff = meanWaveOff;
        p.wavenumber = meanWaveOn;           % individual On mean; may be NaN
        p.validWaveOn = validWaveOn;
        p.validWaveOff = validWaveOff;
        p.groupName = char(datasetGroupNames(onIndex));
        p.runID = char(datasetRunIDs(onIndex));
        if ~isempty(validWaveOn)
            p.wavenumberSpan = max(validWaveOn) - min(validWaveOn);
        end
        if p.wavenumberSpan > wavenumberTolerance
            warning('Timestamp %s: On-scan wavenumber span exceeds tolerance.', char(timestamp));
        end
        % AIVAC is a grouping key, NOT a calibrated optical power.
        p.AIVACLabel = aivacLabel;
        p.AIVAC = aivacOn;
        % Preserve all sorted fields for later analysis without changing input.
        p.dataOn = dataOn;
        p.dataOff = dataOff;
        OnOffData(end+1,1) = p; %#ok<SAGROW>
    end
    numPairs = numel(OnOffData);
    if numPairs == 0
        error('No valid On/Off pairs remain.');
    end
    
    %% Group by filename/run OR original measured-wavenumber method
    if groupByFilename
        % Use identifiers independent of all wavemeter readings.
        % Preserve ScanID and AIVAC as additional grouping keys.
        filenameGroupScanIDs = [OnOffData.ScanID].';
        filenameGroupSettings = [OnOffData.AIVAC].';
        filenameGroupNames = string({OnOffData.groupName}).';
        filenameGroupRuns = string({OnOffData.runID}).';
        if ~separateAcquisitionRuns
            filenameGroupRuns(:) = "";
        end
        filenameGroupKeys = table(filenameGroupScanIDs, filenameGroupSettings, ...
            filenameGroupNames, filenameGroupRuns);
        uniqueFilenameGroups = unique(filenameGroupKeys, 'stable');
        GroupMembers = cell(1,height(uniqueFilenameGroups));
        for k = 1:height(uniqueFilenameGroups)
            GroupMembers{k} = find( ...
                filenameGroupScanIDs == uniqueFilenameGroups.filenameGroupScanIDs(k) & ...
                filenameGroupSettings == uniqueFilenameGroups.filenameGroupSettings(k) & ...
                filenameGroupNames == uniqueFilenameGroups.filenameGroupNames(k) & ...
                filenameGroupRuns == uniqueFilenameGroups.filenameGroupRuns(k)).';
        end
    else
        % The span of pair-mean wavenumbers in any group cannot exceed tolerance.
        % Neither distinct ScanIDs nor different AIVAC settings may be mixed.
        [~, order] = sortrows([[OnOffData.ScanID].', [OnOffData.AIVAC].', ...
            [OnOffData.wavenumber].'], [1 2 3]);
        GroupMembers = {};
        for k = 1:numPairs
            pairIndex = order(k);
            if isempty(GroupMembers)
                GroupMembers{1} = pairIndex;
            else
                firstMember = GroupMembers{end}(1);
                sameScan = OnOffData(pairIndex).ScanID == OnOffData(firstMember).ScanID;
                sameSetting = OnOffData(pairIndex).AIVAC == OnOffData(firstMember).AIVAC;
                waveSpan = OnOffData(pairIndex).wavenumber - OnOffData(firstMember).wavenumber;
                if sameScan && sameSetting && waveSpan <= wavenumberTolerance
                    GroupMembers{end}(end+1) = pairIndex;
                else
                    GroupMembers{end+1} = pairIndex; %#ok<SAGROW>
                end
            end
        end
    end
    numGroups = numel(GroupMembers);
    fprintf('\n%d individual datasets; %d valid pairs; %d skipped timestamp(s); %d groups.\n', ...
        numDatasets, numPairs, numel(SkippedPairs), numGroups);

    %% Assign measured powers and calculate intensities
    % Apply a manual group override if provided; otherwise use the AIVAC default.
    % Unentered powers remain NaN. The original count analysis still runs.
    groupScanID = NaN(numGroups,1);
    groupSetting = NaN(numGroups,1);
    groupWaveMean = NaN(numGroups,1);
    groupWaveMin = NaN(numGroups,1);
    groupWaveMax = NaN(numGroups,1);
    groupWaveStd = NaN(numGroups,1);
    groupValidWaveCount = zeros(numGroups,1);
    groupRejectedWaveCount = zeros(numGroups,1);
    groupNames = strings(numGroups,1);
    groupRunIDs = strings(numGroups,1);
    groupWaveSource = strings(numGroups,1);
    groupPower = NaN(numGroups,1);
    groupIntensity = NaN(numGroups,1);
    groupTimestamp = strings(numGroups,1);
    groupPowerSource = strings(numGroups,1);
    groupNumPairs = zeros(numGroups,1);
    usedOverrides = false(height(GroupPowerOverrides),1);
    for g = 1:numGroups
        members = GroupMembers{g};
        groupScanID(g) = OnOffData(members(1)).ScanID;
        groupSetting(g) = OnOffData(members(1)).AIVAC;
        % Pool valid readings from every retained On/Off pair in the group.
        % All readings are already in optical wavenumber units (doubled once).
        pooledWaveReadings = [vertcat(OnOffData(members).validWaveOn); ...
            vertcat(OnOffData(members).validWaveOff)];
        groupValidWaveCount(g) = numel(pooledWaveReadings);
        groupRejectedWaveCount(g) = ...
            sum(arrayfun(@(q) numel(q.wavenumberOn) + numel(q.wavenumberOff), ...
            OnOffData(members))) - groupValidWaveCount(g);
        groupNames(g) = string(OnOffData(members(1)).groupName);
        groupRunIDs(g) = strjoin(unique(string({OnOffData(members).runID}), 'stable'), ', ');
        if groupByFilename
            groupWaveSource(g) = "Pooled valid On/Off readings";
            if isempty(pooledWaveReadings)
                % Do not invent a frequency or borrow from an unrelated group.
                groupWaveSource(g) = "No valid readings";
                warning(['Group %d, run %s: no valid wavemeter readings. ' ...
                    'Loss-rate fit retained; no spectral point or cross section.'], ...
                    g, char(groupRunIDs(g)));
            else
                groupWaveMean(g) = mean(pooledWaveReadings);
                groupWaveMin(g) = min(pooledWaveReadings);
                groupWaveMax(g) = max(pooledWaveReadings);
                groupWaveStd(g) = std(pooledWaveReadings);
                if groupWaveMax(g) - groupWaveMin(g) > wavenumberTolerance
                    warning(['Group %d, run %s: pooled in-range wavemeter span is %.6g cm^-1. ' ...
                        'Check for in-range outliers or mixed settings.'], ...
                        g, char(groupRunIDs(g)), groupWaveMax(g) - groupWaveMin(g));
                end
            end
        else
            % Preserve the old equal weighting of the individual On means.
            pairMeanWaves = [OnOffData(members).wavenumber];
            groupWaveMean(g) = mean(pairMeanWaves);
            groupWaveMin(g) = min(pairMeanWaves);
            groupWaveMax(g) = max(pairMeanWaves);
            groupWaveStd(g) = std(pairMeanWaves);
            groupWaveSource(g) = "Mean of pair On means";
        end
        groupTimestamp(g) = string(OnOffData(members(1)).timestamp);
        groupNumPairs(g) = numel(members);
        groupPowerSource(g) = "Not entered";
        groupPairTimestamps = string({OnOffData(members).timestamp});
        overrideMatches = ismember(GroupPowerOverrides.Timestamp, groupPairTimestamps);
        if useScanPowerOverrides
            overrideMatches = overrideMatches & (GroupPowerOverrides.ScanID == groupScanID(g));
        end
        overrideRow = find(overrideMatches);
        if numel(overrideRow) > 1
            error('Multiple power overrides for group %d. Enter only one per group.', g);
        elseif numel(overrideRow) == 1
            if usedOverrides(overrideRow)
                error(['Power override timestamp %s matches more than one group. ' ...
                    'Add GroupPowerOverrides.ScanID or use a unique pair timestamp.'], ...
                    char(GroupPowerOverrides.Timestamp(overrideRow)));
            end
            groupPower(g) = GroupPowerOverrides.Power_mW(overrideRow);
            usedOverrides(overrideRow) = true;
            groupPowerSource(g) = "Group override";
        else
            calibrationRow = find(PowerCalibration.AIVAC == groupSetting(g));
            if ~isempty(calibrationRow)
                groupPower(g) = PowerCalibration.Power_mW(calibrationRow);
                if isfinite(groupPower(g))
                    groupPowerSource(g) = "AIVAC default";
                end
            end
        end
        groupIntensity(g) = groupPower(g) * 1e-3 / beamArea_cm2;
        for j = 1:numel(members)
            idx = members(j);
            OnOffData(idx).power = groupPower(g); % legacy field; units now mW
            OnOffData(idx).power_mW = groupPower(g);
            OnOffData(idx).intensity_Wcm2 = groupIntensity(g);
            OnOffData(idx).powerSource = char(groupPowerSource(g));
            OnOffData(idx).groupID = g;
            OnOffData(idx).groupWavenumber = groupWaveMean(g);
        end
    end
    if any(~usedOverrides)
        if groupByFilename
            % A previous calibration may refer to a different input dataset.
            % Never guess a power for a missing timestamp.
            warning('Unused power override timestamp(s), not assigned to any group: %s', ...
                char(strjoin(GroupPowerOverrides.Timestamp(~usedOverrides), ', ')));
        else
            error('Power override timestamp(s) not found in valid groups: %s', ...
                char(strjoin(GroupPowerOverrides.Timestamp(~usedOverrides), ', ')));
        end
    end
    
    % A convenient reference for transcribing powers from the paper records.
    PowerEntryGuide = table((1:numGroups).', groupSetting, groupWaveMean, ...
        groupTimestamp, groupNumPairs, groupPower, groupIntensity, groupPowerSource, ...
        'VariableNames', {'GroupID', 'AIVAC', 'Wavenumber_cm1', 'ExampleTimestamp', ...
        'NumPairs', 'Power_mW', 'Intensity_Wcm2', 'PowerSource'});
    PowerEntryGuide.ScanID = groupScanID;
    PowerEntryGuide.GroupName = groupNames;
    PowerEntryGuide.AcquisitionRun = groupRunIDs;
    PowerEntryGuide.RawWavenumber_cm1 = groupWaveMean / frequencyMultiplier;
    PowerEntryGuide.NumValidWavemeterReadings = groupValidWaveCount;
    PowerEntryGuide.NumRejectedWavemeterReadings = groupRejectedWaveCount;
    PowerEntryGuide.WavenumberSource = groupWaveSource;
    disp(PowerEntryGuide);
    if any(isnan(groupPower))
        warning('%d group(s) have no measured power entered. Raw fits are retained; intensity stays NaN.', ...
            nnz(isnan(groupPower)));
    end
    
    %% Select groups for plotting (does not change the analysis)
    % Zero is a specified power and can be shown in raw and loss-rate plots.
    % Cross sections still require strictly positive intensity.
    plotGroupMask = true(numGroups,1);
    if plotCalibratedPowerMode
        plotGroupMask = isfinite(groupPower);
        fprintf('Calibrated-power mode: %d of %d groups selected for plotting.\n', ...
            nnz(plotGroupMask), numGroups);
        if ~any(plotGroupMask)
            warning('No measured powers entered: calibrated-power figures will be skipped.');
        end
    end
    
    % Validate the optional explicit group selection. Explicit group IDs may
    % include groups that are not plotted in the current plotting mode.
    if printGroupFileNames && ~isempty(fileNameGroupIDs)
        if ~isnumeric(fileNameGroupIDs) || ~isvector(fileNameGroupIDs) || ...
                any(~isfinite(fileNameGroupIDs)) || ...
                any(fileNameGroupIDs ~= fix(fileNameGroupIDs)) || ...
                any(fileNameGroupIDs < 1 | fileNameGroupIDs > numGroups)
            error('fileNameGroupIDs must be [] or integer group IDs between 1 and %d.', numGroups);
        end
    end
    
    %% Average, fit, and plot each AIVAC/wavenumber group
    % One entry per group. Each column in the aligned matrices is one pair;
    % each row is an actual measured time. Missing entries stay NaN.
    fitTemplate = struct('coefficients', [NaN, NaN], 'slope', NaN, ...
        'intercept', NaN, 'slopeSE', NaN, 'R2', NaN, 'numPoints', 0, ...
        'mask', [], 'timeRange_us', [NaN, NaN]);
    groupTemplate = struct('wavenumber', NaN, 'wavenumberMin', NaN, ...
        'wavenumberMax', NaN, 'wavenumberStd', NaN, 'pairIndices', [], ...
        'numPairs', 0, 'AIVACLabels', {{}}, 'AIVAC', NaN, 'ScanID', NaN, ...
        'power_mW', NaN, 'intensity_Wcm2', NaN, 'powerSource', '', ...
        'exampleTimestamp', '', 'time', [], ...
        'lossRatios', [], 'loglossRatios', [], 'numValidRatios', [], ...
        'numValidLogRatios', [], 'OnOffAvg', [], 'OnOffAvgErr', [], ...
        'logOnOffAvg', [], 'logOnOffAvgErr', [], 'rawFit', fitTemplate, ...
        'logFit', fitTemplate, 'lossRate_us', NaN, 'lossRate_ms', NaN, ...
        'lossRate_s', NaN, 'lossRateErr_s', NaN, ...
        'photonWavenumber_cm1', NaN, 'photonEnergy_J', NaN, ...
        'photonFlux_photons_cm2_s', NaN, 'photonFluence_photons_cm2', [], ...
        'crossSection_cm2', NaN, 'crossSectionErr_cm2', NaN, ...
        'groupName', '', 'runID', '', 'wavenumberSource', '', ...
        'numValidWavemeterReadings', 0, 'numRejectedWavemeterReadings', 0);
    OnOffDataAvg = repmat(groupTemplate, numGroups, 1);
    
    for g = 1:numGroups
        members = GroupMembers{g};
        nRep = numel(members);
        groupWave = groupWaveMean(g); % already optical wavenumber; NaN if unknown
        aivac = groupSetting(g);
        labels = unique({OnOffData(members).AIVACLabel});
        if isfinite(groupIntensity(g))
            intensityLabel = sprintf('P = %.4g mW, I = %.4g W/cm^{2}', ...
                groupPower(g), groupIntensity(g));
        else
            intensityLabel = 'Measured power not entered';
        end
    
        % Construct the union of measured time points (ms), without interpolation.
        allTimes = vertcat(OnOffData(members).time);
        time = mergeTimeGrid(allTimes, timeTolerance);
        lossRatios = NaN(numel(time), nRep);
        loglossRatios = NaN(numel(time), nRep);
        for j = 1:nRep
            pair = OnOffData(members(j));
            [found, loc] = ismembertol(pair.time, time, timeTolerance, 'DataScale', 1);
            if ~all(found) || numel(unique(loc)) ~= numel(loc)
                error('Ambiguous time alignment for timestamp %s.', pair.timestamp);
            end
            lossRatios(loc,j) = pair.lossRatio;
            loglossRatios(loc,j) = pair.loglossRatio;
        end
    
        nRatio = sum(isfinite(lossRatios), 2);
        nLog = sum(isfinite(loglossRatios), 2);
        avgRatio = mean(lossRatios, 2, 'omitnan');
        avgLog = mean(loglossRatios, 2, 'omitnan');
        errRatio = std(lossRatios, 0, 2, 'omitnan') ./ sqrt(nRatio);
        errLog = std(loglossRatios, 0, 2, 'omitnan') ./ sqrt(nLog);
        errRatio(nRatio < 2) = NaN;
        errLog(nLog < 2) = NaN;
        time_us = time * 1000;
    
        % Unweighted linear fits. Only the log ratio is forced through zero.
        % The raw Off/On ratio is expected to approach 1, not 0, at t = 0.
        % By default, omit times supported by only one valid repetition.
        rawFit = fitGroupLine(time_us, avgRatio, nRatio, minRepeatsForFit, fitTimeWindow_us, false);
        logFit = fitGroupLine(time_us, avgLog, nLog, minRepeatsForFit, fitTimeWindow_us, true);
        if ~isfinite(logFit.slope)
            warning('Group %.5f cm^-1, AIVAC %.4g: insufficient supported times for a log fit.', groupWave, aivac);
        elseif logFit.numPoints == 2
            warning('Group %.5f cm^-1, AIVAC %.4g: only two fit points; slope SE has one residual degree of freedom.', groupWave, aivac);
        end
        if any(nLog(logFit.mask) ~= nRep)
            fprintf('Group %.5f cm^-1, AIVAC %.4g: repetition coverage varies within the log fit.\n', groupWave, aivac);
        end
    
        a = groupTemplate;
        a.wavenumber = groupWave;
        a.wavenumberMin = groupWaveMin(g);
        a.wavenumberMax = groupWaveMax(g);
        a.wavenumberStd = groupWaveStd(g);
        a.groupName = char(groupNames(g));
        a.runID = char(groupRunIDs(g));
        a.wavenumberSource = char(groupWaveSource(g));
        a.numValidWavemeterReadings = groupValidWaveCount(g);
        a.numRejectedWavemeterReadings = groupRejectedWaveCount(g);
        a.pairIndices = members;
        a.numPairs = nRep;
        a.AIVACLabels = labels;
        a.AIVAC = aivac;
        a.ScanID = groupScanID(g);
        a.power_mW = groupPower(g);
        a.intensity_Wcm2 = groupIntensity(g);
        a.powerSource = char(groupPowerSource(g));
        a.exampleTimestamp = char(groupTimestamp(g));
        a.time = time;                      % ms
        a.lossRatios = lossRatios;
        a.loglossRatios = loglossRatios;
        a.numValidRatios = nRatio;
        a.numValidLogRatios = nLog;
        a.OnOffAvg = avgRatio;
        a.OnOffAvgErr = errRatio;
        a.logOnOffAvg = avgLog;
        a.logOnOffAvgErr = errLog;
        a.rawFit = rawFit;
        a.logFit = logFit;
        a.lossRate_us = logFit.slope;
        a.lossRate_ms = logFit.slope * 1e3;
        a.lossRate_s = logFit.slope * 1e6;
        a.lossRateErr_s = logFit.slopeSE * 1e6;
        % Photon energy of the light at the atoms: E = h*c*wavenumber.
        % The factor 100 converts the optical wavenumber from cm^-1 to m^-1.
        a.photonWavenumber_cm1 = groupWave;
        a.photonEnergy_J = h_Js * c_m_s * 100 * a.photonWavenumber_cm1;
        a.photonFluence_photons_cm2 = NaN(size(time));
    
        % For a rectangular pulse, photon fluence F = I*t_on/(h*nu).
        % With equal initial populations: log(Off/On) = sigma*F = Gamma*t_on.
        % The original time is in ms and is the actual laser ON duration.
        % Gamma is already in s^-1: sigma = Gamma*(h*nu)/I.
        % Do NOT divide or multiply the fitted rate by pulse duration again.
        % Treat power and beam diameter as exact for the slope SE propagation.
        if isfinite(a.photonEnergy_J) && a.photonEnergy_J > 0 && ...
                isfinite(a.intensity_Wcm2) && a.intensity_Wcm2 > 0
            a.photonFlux_photons_cm2_s = a.intensity_Wcm2 / a.photonEnergy_J;
            a.photonFluence_photons_cm2 = a.photonFlux_photons_cm2_s .* (time_us * 1e-6);
            a.crossSection_cm2 = a.lossRate_s * a.photonEnergy_J / a.intensity_Wcm2;
            a.crossSectionErr_cm2 = a.lossRateErr_s * a.photonEnergy_J / a.intensity_Wcm2;
        end
        % Retain signed estimates (including negative noisy slopes). Missing
        % power or a missing fit yields NaN, not a zero cross section.
        OnOffDataAvg(g) = a;
    
        fprintf('Group %d: ScanID %.15g, AIVAC %.4g, %.5f cm^-1, %d pairs, %d log fit points, slope %.6g s^-1.\n', ...
            g, a.ScanID, aivac, groupWave, nRep, logFit.numPoints, a.lossRate_s);
    
        % Optional filename report. Do this before skipping unplotted groups
        % so that explicitly requested group IDs are always available.
        if printGroupFileNames
            if isempty(fileNameGroupIDs)
                reportThisGroup = plotGroupMask(g) && isfinite(a.lossRate_s);
            else
                reportThisGroup = ismember(g, fileNameGroupIDs);
            end
            if reportThisGroup
                fprintf('\n--- Input files for Group %d (ScanID %.15g) ---\n', g, a.ScanID);
                fprintf('Wavenumber: %.5f cm^-1 | AIVAC: %.4g | Power: %.5g mW | Intensity: %.5g W/cm^2\n', ...
                    groupWave, aivac, a.power_mW, a.intensity_Wcm2);
                fprintf('Loss rate: %.6g s^-1 | %d On/Off pairs\n', a.lossRate_s, nRep);
                for j = 1:nRep
                    pair = OnOffData(members(j));
                    validLog = isfinite(loglossRatios(:,j));
                    usedInFit = validLog & logFit.mask & isfinite(a.lossRate_s);
                    fprintf('\nPair %d/%d (timestamp %s): %d valid log points; %d used in fit\n', ...
                        j, nRep, pair.timestamp, nnz(validLog), nnz(usedInFit));
                    % Original first filename identifies the scan, even if
                    % its time order was reversed during analysis.
                    fprintf('  408 On : %s\n', char(fileNames(pair.onIndex)));
                    fprintf('  408 Off: %s\n', char(fileNames(pair.offIndex)));
    
                    if printEveryTimePointFile
                        [found, loc] = ismembertol(pair.time, time, timeTolerance, 'DataScale', 1);
                        % The same mapping was verified above when averaging.
                        assert(all(found), 'Filename report: time alignment failed.');
                        onFiles = timePointFileNames(pair.dataOn, numel(pair.time));
                        offFiles = timePointFileNames(pair.dataOff, numel(pair.time));
                        for q = 1:numel(pair.time)
                            if usedInFit(loc(q))
                                status = 'included in log fit';
                            elseif validLog(loc(q))
                                status = 'averaged, not fitted';
                            else
                                status = 'invalid log ratio';
                            end
                            fprintf('    t = %.9g us (%s)\n', pair.time(q)*1000, status);
                            fprintf('      On : %s\n', char(onFiles(q)));
                            fprintf('      Off: %s\n', char(offFiles(q)));
                        end
                    end
                end
                fprintf('--- End of Group %d ---\n\n', g);
            end
        end
    
        % Keep all fitted results, but skip figures for uncalibrated groups
        % in calibrated-power mode.
        if ~plotGroupMask(g)
            continue;
        end
    
        % Label the group with measured power rather than AIVAC in the new mode.
        if plotCalibratedPowerMode
            groupPlotLabel = sprintf('P = %.5g mW', groupPower(g));
            groupDetailLabel = sprintf('I = %.5g W/cm^{2}', groupIntensity(g));
        else
            groupPlotLabel = sprintf('AIVAC %.4g', aivac);
            groupDetailLabel = intensityLabel;
        end
    
        % Make individual figure names distinct between scans (also for savefig).
        if plotByScanID
            groupPlotLabel = sprintf('ScanID %.15g, %s', a.ScanID, groupPlotLabel);
        end
        if groupByFilename
            groupPlotLabel = sprintf('%s, Group %d, Run %s', ...
                groupPlotLabel, g, a.runID);
        end

        % One separate figure per group: individual and average log plots.
        % Use generated colors so there is no fixed marker/color limit.
        colors = lines(nRep);
        figure('Name', sprintf('Log loss at %.5f cm^-1, %s', groupWave, groupPlotLabel), 'NumberTitle', 'off');
        subplot(2,1,1);
        hold on;
        for j = 1:nRep
            pair = OnOffData(members(j));
            plot(pair.time * 1000, pair.loglossRatio, '-o', ...
                'Color', colors(j,:), 'MarkerSize', 4, ...
                'DisplayName', sprintf('Rep %d (%s)', j, pair.timestamp));
        end
        xlabel('Time (\mus)');
        ylabel('ln(408 Off / 408 On)');
        title({sprintf('%.5f cm^{-1}, %s: %d pairs', groupWave, groupPlotLabel, nRep), groupDetailLabel});
        legend('show', 'Location', 'best');
        grid on; box on; hold off;
    
        subplot(2,1,2);
        hold on;
        plotMeanAndFit(time_us, avgLog, errLog, logFit, true, a.crossSection_cm2);
        xlabel('Time (\mus)');
        ylabel('ln(408 Off / 408 On)');
        title('Mean logarithmic loss ratio and zero-intercept linear fit');
        legend('show', 'Location', 'best');
        grid on; box on; hold off;
    
        % Optional additional figures preserve the earlier raw-data analysis.
        if plotRawFigures
            figure('Name', sprintf('Raw data at %.5f cm^-1, %s', groupWave, groupPlotLabel), 'NumberTitle', 'off');
            %subplot(2,1,1);
            hold on;
            for j = 1:nRep
                pair = OnOffData(members(j));
                plot(pair.time * 1000, pair.OffsfiIntegral, '-o', ...
                    'Color', colors(j,:), 'MarkerSize', 4, ...
                    'DisplayName', sprintf('Off - Rep %d', j));
                plot(pair.time * 1000, pair.OnsfiIntegral, '--s', ...
                    'Color', colors(j,:), 'MarkerSize', 4, ...
                    'DisplayName', sprintf('On - Rep %d', j));
            end
            xlabel('Time (\mus)'); ylabel('Total MCS Counts');
            title({sprintf('%.5f cm^{-1}, %s: raw counts', groupWave, groupPlotLabel), groupDetailLabel});
            legend('show', 'Location', 'best');
            grid on; box on; hold off;
            %subplot(2,1,2);
            % hold on;
            % plotMeanAndFit(time_us, avgRatio, errRatio, rawFit, false);
            % xlabel('Time (\mus)');ssRateErr ylabel('408 Off Counts / 408 On Counts');
            % title('Mean loss ratio and linear fit');
            % legend('show', 'Location', 'best');
            % grid on; box on; hold off;
        end
    end
    
    %% Final spectrum: differential loss rate versus wavenumber
    wavenumbers = [OnOffDataAvg.wavenumber].';
    lossRates = [OnOffDataAvg.lossRate_s].';
    lossRateErrors = [OnOffDataAvg.lossRateErr_s].';
    numRepetitions = [OnOffDataAvg.numPairs].';
    numFitPoints = arrayfun(@(a) a.logFit.numPoints, OnOffDataAvg);
    fitR2 = arrayfun(@(a) a.logFit.R2, OnOffDataAvg);
    minWave = [OnOffDataAvg.wavenumberMin].';
    maxWave = [OnOffDataAvg.wavenumberMax].';
    waveStd = [OnOffDataAvg.wavenumberStd].';
    fitRanges = vertcat(OnOffDataAvg.logFit);
    fitRanges = vertcat(fitRanges.timeRange_us);
    aivacValues = [OnOffDataAvg.AIVAC].';
    powers_mW = [OnOffDataAvg.power_mW].';
    intensities_Wcm2 = [OnOffDataAvg.intensity_Wcm2].';
    photonWavenumbers_cm1 = [OnOffDataAvg.photonWavenumber_cm1].';
    photonEnergies_J = [OnOffDataAvg.photonEnergy_J].';
    photonFluxes_photons_cm2_s = [OnOffDataAvg.photonFlux_photons_cm2_s].';
    crossSections_cm2 = [OnOffDataAvg.crossSection_cm2].';
    crossSectionErrors_cm2 = [OnOffDataAvg.crossSectionErr_cm2].';
    settingLabels = strings(numGroups,1);
    for g = 1:numGroups
        settingLabels(g) = string(strjoin(OnOffDataAvg(g).AIVACLabels, ', '));
    end
    Spectrum = table(wavenumbers, lossRates, lossRateErrors, numRepetitions, ...
        numFitPoints, fitR2, minWave, maxWave, waveStd, fitRanges(:,1), ...
        fitRanges(:,2), settingLabels, aivacValues, powers_mW, intensities_Wcm2, ...
        photonWavenumbers_cm1, photonEnergies_J, photonFluxes_photons_cm2_s, ...
        crossSections_cm2, crossSectionErrors_cm2, groupTimestamp, groupPowerSource, ...
        'VariableNames', {'Wavenumber_cm1', 'LossRate_s1', 'SlopeSE_s1', 'NumPairs', ...
        'NumFitPoints', 'R2', 'WavenumberMin_cm1', 'WavenumberMax_cm1', ...
        'WavenumberStd_cm1', 'FitStart_us', 'FitEnd_us', 'AIVACSettings', ...
        'AIVAC', 'Power_mW', 'Intensity_Wcm2', 'PhotonWavenumber_cm1', ...
        'PhotonEnergy_J', 'PhotonFlux_photons_cm2_s', 'CrossSection_cm2', ...
        'CrossSectionSE_cm2', 'ExampleTimestamp', 'PowerSource'});
    Spectrum.ScanID = groupScanID;
    Spectrum.GroupName = groupNames;
    Spectrum.AcquisitionRun = groupRunIDs;
    Spectrum.RawWavenumber_cm1 = groupWaveMean / frequencyMultiplier;
    Spectrum.NumValidWavemeterReadings = groupValidWaveCount;
    Spectrum.NumRejectedWavemeterReadings = groupRejectedWaveCount;
    Spectrum.WavenumberSource = groupWaveSource;
    disp(Spectrum);
    
    % Both spectra use the optical wavenumber (already frequency doubled).
    % In calibrated-power mode, the loss-rate legend uses measured power (mW).
    % Otherwise preserve the original AIVAC-based spectrum.
    % Fit displayed points; ScanID mode fits each ScanID independently.
    % Empty fit results indicate that fitting was disabled or unavailable.
    LossRateLorentzianFit = [];
    CrossSectionLorentzianFit = [];
    if plotByScanID
        LossRateLorentzianFit = plotSpectrumByScanID(wavenumbers, lossRates, lossRateErrors, ...
            groupScanID, plotGroupMask, 'Differential loss rate (s^{-1})', ...
            '408 differential loss rate vs. wavenumber by ScanID', fitLorentzianSpectrum);
    elseif plotCalibratedPowerMode
        LossRateLorentzianFit = plotSpectrumByCalibration(wavenumbers, lossRates, lossRateErrors, ...
            powers_mW, plotGroupMask, 'P = %.5g mW', ...
            'Differential loss rate (s^{-1})', ...
            '408 differential loss rate vs. wavenumber', fitLorentzianSpectrum);
    else
        LossRateLorentzianFit = plotSpectrumBySetting(wavenumbers, lossRates, lossRateErrors, aivacValues, ...
            intensities_Wcm2, 'Differential loss rate (s^{-1})', ...
            '408 differential loss rate vs. wavenumber', fitLorentzianSpectrum);
    end
    
    % OPTIONAL effective 408-induced loss cross section spectrum.
    % A cross section requires positive intensity and a valid fitted slope.
    % An intensity-independent cross section assumes linear response.
    % photonWavenumbers_cm1 already includes frequencyMultiplier. Use it
    % for both plotting and Lorentzian fitting (do not double it again).
    if plotCrossSectionSpectrum
        validCrossSection = plotGroupMask & isfinite(crossSections_cm2) & ...
            isfinite(intensities_Wcm2) & intensities_Wcm2 > 0;
        if any(validCrossSection)
            if plotByScanID
                CrossSectionLorentzianFit = plotSpectrumByScanID(photonWavenumbers_cm1, ...
                    crossSections_cm2, crossSectionErrors_cm2, groupScanID, ...
                    validCrossSection, 'Effective loss cross section (cm^{2})', ...
                    '408 loss cross section by ScanID', fitLorentzianSpectrum);
            elseif plotCalibratedPowerMode
                % Label by actual intensity, NOT AIVAC. With a fixed beam
                % diameter, colors/markers correspond to the power spectrum.
                CrossSectionLorentzianFit = plotSpectrumByCalibration(photonWavenumbers_cm1, crossSections_cm2, crossSectionErrors_cm2, ...
                    intensities_Wcm2, plotGroupMask, 'I = %.5g W/cm^{2}', ...
                    'Effective loss cross section (cm^{2})', ...
                    '408 loss cross section line', fitLorentzianSpectrum);
            else
                CrossSectionLorentzianFit = plotSpectrumBySetting(photonWavenumbers_cm1, crossSections_cm2, crossSectionErrors_cm2, ...
                    aivacValues, intensities_Wcm2, ...
                    'Effective loss cross section (cm^{2})', ...
                    '408 loss cross section line', fitLorentzianSpectrum);
            end
            xlabel('Wavenumber (cm^{-1})');
            if any(~validCrossSection)
                warning('%d group(s) omitted from cross-section plot: missing valid wavenumber, positive power or valid slope.', ...
                    nnz(~validCrossSection));
            end
        else
            warning('No cross sections to plot: check the valid wavenumbers, positive ON-state powers and log fits.');
        end
    end
    
    if saveResults
        save('OnOffWavenumberCrossSectionAnalysis.mat', 'OnOffData', 'OnOffDataAvg', ...
            'Spectrum', 'SkippedPairs', 'GroupMembers', 'wavenumberTolerance', ...
            'validWavemeterRange_cm1', 'validOpticalRange_cm1', ...
            'groupByFilename', 'separateAcquisitionRuns', ...
            'timeTolerance', 'minRepeatsForFit', 'fitTimeWindow_us', ...
            'PowerCalibration', 'GroupPowerOverrides', 'PowerEntryGuide', ...
            'beamDiameter_um', 'beamArea_cm2', 'plotCrossSectionSpectrum', ...
            'plotCalibratedPowerMode', 'plotGroupMask', ...
            'plotByScanID', 'datasetScanIDs', 'groupScanID', ...
            'printGroupFileNames', 'fileNameGroupIDs', 'printEveryTimePointFile', ...
            'frequencyMultiplier', 'h_Js', 'c_m_s', 'fitLorentzianSpectrum', ...
            'LossRateLorentzianFit', 'CrossSectionLorentzianFit');
        writetable(Spectrum, 'OnOffWavenumberCrossSectionSpectrum.csv');
        writetable(PowerEntryGuide, 'OnOffPowerEntryGuide.csv');
        
        % Save all the open figures and put them in the out file in a
        % saved_figs_file
        outDir = "out/saved_figs";
        if ~exist(outDir, "dir")
            mkdir(outDir);
        end
        
        figs = findobj(allchild(0), "flat", "Type", "figure");
        
        for k = 1:numel(figs)
            if ~isempty(figs(k).Name)
                baseName = matlab.lang.makeValidName(figs(k).Name);
            elseif ~isempty(figs(k).Number)
                baseName = "Figure_" + figs(k).Number;
            else
                baseName = "Untitled_" + k;
            end
            savefig(figs(k), fullfile(outDir, baseName + ".fig"));
        end
    end
    
    % Return the original output fields even when Lorentzian fitting is off.
    output.analyVar = analyVar;
    output.indivDataset = indivDataset;
    output.avgDataset = avgDataset;

    %% Local functions (keep at the end of the function)
    function names = timePointFileNames(data, n)
        % Prefer actual MCS filenames; fall back to the atom-file identifiers.
        % The dataset is already sorted, including time-dependent file fields.
        if isfield(data, 'fileMCS') && numel(data.fileMCS) == n
            names = string(data.fileMCS(:));
        elseif isfield(data, 'fileAtom') && numel(data.fileAtom) == n
            names = string(data.fileAtom(:));
        else
            % Do not guess which files correspond to individual time points.
            names = repmat("<time-point filename unavailable>", n, 1);
        end
    end
    
    function [value, label] = readAIVAC(filename)
        % Accept both AIVAC (older files) and AIVCA (newer files).
        % The leading '-' in the supplied names is a filename separator.
        tokens = regexp(char(filename), ...
            '(?:^|[-_])([0-9]+(?:\.[0-9]+)?)(?:AIVAC|AIVCA)(?=$|[-_])', 'tokens');
        value = NaN;
        label = '';
        if numel(tokens) == 1
            label = tokens{1}{1};
            value = str2double(label);
        end
    end
    
    function lorentzFit = plotSpectrumBySetting(wave, rate, rateErr, setting, intensity, yLabel, plotTitle, fitLorentzianSpectrum)
        lorentzFit = [];
        settings = unique(setting);
        colors = lines(numel(settings));
        markers = {'o','s','^','d','v','>','<','p','h'};
        figure('Name', plotTitle, 'NumberTitle', 'off');
        hold on;
        for k = 1:numel(settings)
            same = setting == settings(k);
            valid = same & isfinite(wave) & isfinite(rate);
            if ~any(valid), continue; end
            knownI = intensity(same);
            if all(isfinite(knownI)) && all(knownI == knownI(1))
                label = sprintf('AIVAC %.4g (%.4g W/cm^{2})', settings(k), knownI(1));
            elseif all(isnan(knownI))
                label = sprintf('AIVAC %.4g (power not entered)', settings(k));
            else
                label = sprintf('AIVAC %.4g (group-specific or missing I)', settings(k));
            end
            marker = markers{mod(k-1, numel(markers))+1};
            plot(wave(valid), rate(valid), 'LineStyle', 'none', 'Marker', marker, ...
                'Color', colors(k,:), 'MarkerFaceColor', colors(k,:), ...
                'MarkerSize', 7, 'DisplayName', label);
            withError = valid & isfinite(rateErr);
            if any(withError)
                errorbar(wave(withError), rate(withError), rateErr(withError), ...
                    'Color', colors(k,:), 'LineStyle', 'none', 'LineWidth', 1.2, ...
                    'HandleVisibility', 'off');
            end
        end
        xlabel('Wavenumber (cm^{-1})'); ylabel(yLabel); title(plotTitle);
        % Fit the same finite points that were plotted above.
        if fitLorentzianSpectrum
            validSpectrum = isfinite(setting) & isfinite(wave) & isfinite(rate);
            lorentzFit = fitLorentzian(wave(validSpectrum), rate(validSpectrum), plotTitle);
        end
        if any(isfinite(wave) & isfinite(rate))
            legend('show', 'Location', 'best');
        end
        grid on; box on; hold off;
    end
    
    function lorentzFit = plotSpectrumByCalibration(wave, rate, rateErr, calibration, groupMask, labelFormat, yLabel, plotTitle, fitLorentzianSpectrum)
        lorentzFit = [];
        % Group the plot legend by the actual calibrated quantity:
        % measured power (mW) or flat-top intensity (W/cm^2).
        % Only the visualization changes. Independent fits are not combined.
        wave = wave(:);
        rate = rate(:);
        rateErr = rateErr(:);
        calibration = calibration(:);
        groupMask = groupMask(:);
        eligible = groupMask & isfinite(calibration);
        valid = eligible & isfinite(wave) & isfinite(rate);
        if ~any(valid)
            warning('No calibrated data to plot: %s.', plotTitle);
            return;
        end
    
        % Include all specified calibration levels in the color assignment,
        % even if a level has no valid slope/cross section in this figure.
        % The same ordering is used for power and intensity with fixed area.
        levels = unique(calibration(eligible));
        colors = lines(numel(levels));
        markers = {'o','s','^','d','v','>','<','p','h'};
    
        figure('Name', plotTitle, 'NumberTitle', 'off');
        hold on;
        for k = 1:numel(levels)
            same = valid & calibration == levels(k);
            if ~any(same), continue; end
            label = sprintf(labelFormat, levels(k));
            marker = markers{mod(k-1, numel(markers))+1};
    
            % Use markers only: these are distinct spectral measurements.
            plot(wave(same), rate(same), 'LineStyle', 'none', 'Marker', marker, ...
                'Color', colors(k,:), 'MarkerFaceColor', colors(k,:), ...
                'MarkerSize', 7, 'DisplayName', label);
    
            % Plot finite slope-based uncertainties separately so an undefined
            % uncertainty does not hide an otherwise valid estimate.
            withError = same & isfinite(rateErr);
            if any(withError)
                errorbar(wave(withError), rate(withError), rateErr(withError), ...
                    'Color', colors(k,:), 'LineStyle', 'none', 'LineWidth', 1.2, ...
                    'HandleVisibility', 'off');
            end
        end
        xlabel('Wavenumber (cm^{-1})'); ylabel(yLabel); title(plotTitle);
        % Use exactly the displayed calibrated data, excluding unentered powers.
        if fitLorentzianSpectrum
            lorentzFit = fitLorentzian(wave(valid), rate(valid), plotTitle);
        end
        legend('show', 'Location', 'best');
        grid on; box on; hold off;
    end
    
    function scanFits = plotSpectrumByScanID(scanWave, scanY, scanYErr, scanIDs, scanMask, scanYLabel, scanPlotTitle, doScanFit)
        % Plot independent spectra by ScanID, not power or AIVAC.
        % Keep colors consistent between the rate and cross-section spectra,
        % even if a ScanID has missing cross sections.
        scanFits = struct('ScanID', {}, 'Fit', {});
        scanWave = scanWave(:);
        scanY = scanY(:);
        scanYErr = scanYErr(:);
        scanIDs = scanIDs(:);
        scanValid = scanMask(:) & isfinite(scanIDs) & ...
            isfinite(scanWave) & isfinite(scanY);
        if ~any(scanValid)
            warning('No valid ScanID data to plot: %s.', scanPlotTitle);
            return;
        end
        scanLevels = unique(scanIDs(isfinite(scanIDs)));
        scanColors = lines(numel(scanLevels));
        scanMarkers = {'o','s','^','d','v','>','<','p','h'};

        figure('Name', scanPlotTitle, 'NumberTitle', 'off');
        hold on;
        for scanK = 1:numel(scanLevels)
            scanSame = scanValid & scanIDs == scanLevels(scanK);
            if ~any(scanSame), continue; end
            scanColor = scanColors(scanK,:);
            scanMarker = scanMarkers{mod(scanK-1, numel(scanMarkers))+1};
            % Sort within the series; retain each measured point and error bar.
            scanIdx = find(scanSame);
            [~, scanOrder] = sort(scanWave(scanIdx));
            scanIdx = scanIdx(scanOrder);
            plot(scanWave(scanIdx), scanY(scanIdx), 'LineStyle', 'none', ...
                'Marker', scanMarker, 'Color', scanColor, 'MarkerFaceColor', scanColor, ...
                'MarkerSize', 7, 'DisplayName', sprintf('ScanID %.15g', scanLevels(scanK)));
            scanErrMask = scanSame & isfinite(scanYErr);
            if any(scanErrMask)
                errorbar(scanWave(scanErrMask), scanY(scanErrMask), scanYErr(scanErrMask), ...
                    'Color', scanColor, 'LineStyle', 'none', 'LineWidth', 1.2, ...
                    'HandleVisibility', 'off');
            end

            % Never fit across different ScanIDs. Reuse the original fitter.
            if doScanFit
                scanOneFit = fitLorentzian(scanWave(scanSame), scanY(scanSame), ...
                    sprintf('%s (ScanID %.15g)', scanPlotTitle, scanLevels(scanK)), ...
                    scanColor, scanLevels(scanK));
                if ~isempty(scanOneFit)
                    scanFits(end+1) = struct('ScanID', scanLevels(scanK), ...
                        'Fit', scanOneFit); %#ok<AGROW>
                end
            end
        end
        xlabel('Optical wavenumber (cm^{-1})'); ylabel(scanYLabel);
        if ~isempty(scanFits)
            title({scanPlotTitle, 'f(x) = B + A\Gamma / [(x-x_0)^2 + \Gamma^2/4]'}, ...
                'Interpreter', 'tex', 'FontWeight', 'normal');
        else
            title(scanPlotTitle);
        end
        legend('show', 'Location', 'best');
        grid on; box on; hold off;
    end

    function data = sortDatasetByTime(data)
        % Reorder vectors and arrays whose first dimension is time.
        % Assumes that a matching dimension indicates time-dependent data.
        originalTime = data.imagevcoAtom;
        [sortedTime, idx] = sort(double(originalTime(:)), 'ascend');
        n = numel(idx);
        fields = fieldnames(data);
        for k = 1:numel(fields)
            field = fields{k};
            if strcmp(field, 'imagevcoAtom'), continue; end
            v = data.(field);
            if isempty(v) || isscalar(v), continue; end
            if isnumeric(v) || islogical(v) || iscell(v) || isstring(v) || ...
                    isstruct(v) || isdatetime(v) || isduration(v) || iscategorical(v)
                if isvector(v) && numel(v) == n
                    data.(field) = v(idx);
                elseif size(v,1) == n
                    subs = repmat({':'}, 1, ndims(v));
                    subs{1} = idx;
                    data.(field) = v(subs{:});
                end
            elseif istable(v) && height(v) == n
                data.(field) = v(idx,:);
            end
        end
        data.imagevcoAtom = sortedTime;
    end
    
    function time = mergeTimeGrid(allTimes, tol)
        % Absolute tolerance in ms. Keep actual measured times as representatives.
        v = sort(allTimes(:));
        time = zeros(size(v));
        n = 0;
        for k = 1:numel(v)
            if n == 0 || v(k) - time(n) > tol
                n = n + 1;
                time(n) = v(k);
            end
        end
        time = time(1:n);
    end
    
    function result = fitGroupLine(x, y, n, minRepeats, window, forceZeroIntercept)
        % Unweighted least squares, with an optional zero-intercept constraint.
        % Keep [slope, intercept] coefficients for downstream polyval calls.
        % The output is named result so it does not shadow MATLAB's fit().
        mask = isfinite(x) & isfinite(y) & n >= minRepeats & ...
            x >= window(1) & x <= window(2);
        result = struct('coefficients', [NaN, NaN], 'slope', NaN, ...
            'intercept', NaN, 'slopeSE', NaN, 'R2', NaN, ...
            'numPoints', nnz(mask), 'mask', mask, 'timeRange_us', [NaN, NaN]);
        if result.numPoints < 2, return; end
        xFit = x(mask); yFit = y(mask);
        xFit = xFit(:); yFit = yFit(:);
    
        if forceZeroIntercept
            % y = a*x: one fitted parameter, intercept fixed at zero.
            Sxx = sum(xFit.^2);
            if Sxx <= 0, return; end
            % Closed-form slope is also an exact starting point for fit().
            a0 = (xFit.' * yFit) / Sxx;
            if exist('fittype', 'file') ~= 0 && ...
                    license('test', 'Curve_Fitting_Toolbox')
                ft = fittype('a*x');
                fitfunction = fit(xFit, yFit, ft, 'StartPoint', a0);
                result.slope = fitfunction.a;
            else
                % Equivalent ordinary least-squares solution without toolbox.
                result.slope = a0;
            end
            result.coefficients = [result.slope, 0];
            numParameters = 1;
        else
            % Preserve the free-intercept fit of the unlogged ratio.
            Sxx = sum((xFit - mean(xFit)).^2);
            if Sxx <= 0, return; end
            result.coefficients = polyfit(xFit, yFit, 1);
            result.slope = result.coefficients(1);
            numParameters = 2;
        end
    
        result.intercept = result.coefficients(2);
        result.timeRange_us = [min(xFit), max(xFit)];
        residuals = yFit - polyval(result.coefficients, xFit);
        SSE = sum(residuals.^2);
        % Retain the centered R^2 definition used by the previous version.
        % R^2 can be negative when the intercept is constrained to zero.
        SST = sum((yFit - mean(yFit)).^2);
        if SST > 0, result.R2 = 1 - SSE/SST; end
        % A zero-intercept model uses N-1 residual degrees of freedom and
        % sum(x^2), rather than N-2 and sum((x-mean(x))^2).
        if result.numPoints > numParameters
            result.slopeSE = sqrt(SSE / (result.numPoints - numParameters) / Sxx);
        end
    end
    
    function plotMeanAndFit(time_us, avg, err, fit, isLog, sigma_cm2)
        if nargin < 6
            sigma_cm2 = NaN;
        end
        % Plot all averages, distinguishing the points omitted from the fit.
        included = fit.mask & isfinite(avg);
        excluded = ~fit.mask & isfinite(avg);
        if any(included)
            plot(time_us(included), avg(included), 'ko', 'MarkerFaceColor', 'k', ...
                'DisplayName', 'Mean (fit points)');
        end
        if any(excluded)
            plot(time_us(excluded), avg(excluded), 'o', 'Color', [0.55 0.55 0.55], ...
                'DisplayName', 'Mean (not fitted)');
        end
        validErr = isfinite(avg) & isfinite(err);
        if any(validErr)
            errorbar(time_us(validErr), avg(validErr), err(validErr), 'k', ...
                'LineStyle', 'none', 'HandleVisibility', 'off');
        end
        if isfinite(fit.slope)
            if isLog
                % Extend the constrained curve to the origin for visualization.
                % No synthetic zero-time observation is added to the fit.
                fitTimes = linspace(min(0, fit.timeRange_us(1)), ...
                    max(0, fit.timeRange_us(2)), 200);
                % x is plotted in us; report both the plotted slope and physical rate.
                fitLabel = sprintf(['y = mx FIT: m = %.4g \\mus^{-1}\n' ...
                    '\\Gamma_{AI} = %.4g s^{-1}'], fit.slope, fit.slope * 1e6);
                if isfinite(sigma_cm2)
                    fitLabel = sprintf('%s\n\\sigma = %.4e cm^{2}', fitLabel, sigma_cm2);
                end
            else
                fitTimes = linspace(fit.timeRange_us(1), fit.timeRange_us(2), 200);
                fitLabel = sprintf('Slope = %.4g \\mus^{-1}', fit.slope);
            end
            plot(fitTimes, polyval(fit.coefficients, fitTimes), 'r-', ...
                'LineWidth', 1.5, 'DisplayName', fitLabel);
        end
    end
    
    
    function result = fitLorentzian(wave, y, plotTitle, scanFitColor, scanFitID)
        % Optional color and ID for the separate per-ScanID overlays.
        scanOverlay = nargin >= 5;
        if ~scanOverlay
            scanFitColor = 'k';
        end
        % Fit and overlay a single Lorentzian peak with a constant background:
        % y = B + A*Gamma ./ ((wave - x0).^2 + Gamma^2/4).
        % A is the integrated-area coefficient (area above B = 2*pi*A),
        % not the peak height. Gamma is the full width at half maximum.
        % Unweighted least squares; positive peak amplitude and FWHM.
        % Uses base MATLAB fminsearch (no Curve Fitting Toolbox required).
        % Parameters are reported in the supplied wavenumber coordinate:
        % optical wavenumber for both spectra in this version.
        result = [];
        wave = wave(:);
        y = y(:);
        valid = isfinite(wave) & isfinite(y);
        wave = wave(valid);
        y = y(valid);
    
        % Four free parameters: require at least five distinct wavenumbers.
        if numel(unique(wave)) < 5 || max(y) == min(y)
            warning('Lorentzian fit skipped for %s: need at least five distinct wavenumbers and nonconstant data.', plotTitle);
            return;
        end
    
        % Rescale both axes for numerical stability (especially cm^2 data).
        xSpan = max(wave) - min(wave);
        xRef = min(wave) + xSpan/2;
        yScale = max(abs(y));
        x = (wave - xRef) / xSpan;
        z = y / yScale;
    
        % p = [B/yScale, log(A/(yScale*xSpan)), (x0-xRef)/xSpan,
        %      log(Gamma/xSpan)]. Logs ensure positive A and Gamma.
        model = @(p, xq) p(1) + exp(p(2))*exp(p(4)) ./ ...
            ((xq - p(3)).^2 + exp(p(4))^2/4);
        objective = @(p) sum((model(p, x) - z).^2);
        [peak, peakIndex] = max(z);
        background0 = min(z);
        amplitude0 = peak - background0;
    
        % Try a few initial centers and widths to reduce sensitivity to guesses.
        options = optimset('Display', 'off', 'MaxIter', 3000, ...
            'MaxFunEvals', 6000, 'TolX', 1e-9, 'TolFun', 1e-10);
        bestSSE = Inf;
        bestP = [];
        for center0 = [x(peakIndex), 0]
            for width0 = [0.1, 0.3, 1]
                % A = (peak height above background)*Gamma/4.
                A0 = amplitude0 * width0/4;
                p0 = [background0, log(A0), center0, log(width0)];
                [p, SSE, exitflag] = fminsearch(objective, p0, options);
                if exitflag > 0 && isfinite(SSE) && SSE < bestSSE && ...
                        all(isfinite(p)) && isfinite(exp(p(2))) && ...
                        isfinite(exp(p(4))) && exp(p(2)) > 0 && exp(p(4)) > 0
                    bestP = p;
                    bestSSE = SSE;
                end
            end
        end
        if isempty(bestP)
            warning('Lorentzian fit did not converge for %s. Data remain plotted.', plotTitle);
            return;
        end
    
        % Convert the fit parameters back to physical units.
        result = struct();
        result.A = yScale * xSpan * exp(bestP(2));
        result.B = yScale * bestP(1);
        result.x0_cm1 = xRef + xSpan * bestP(3);
        result.Gamma_cm1 = xSpan * exp(bestP(4));
        result.formula = 'f(x) = B + A*Gamma/((x-x0)^2 + Gamma^2/4)';
        % Preserve the previous field names and their physical meanings.
        result.background = result.B;
        result.center_cm1 = result.x0_cm1;
        result.FWHM_cm1 = result.Gamma_cm1;
        result.amplitude = 4 * result.A / result.Gamma_cm1; % peak height above B
        result.peakValue = result.B + result.amplitude;
        result.integratedArea = 2*pi*result.A; % integral of f(x)-B over all x
        result.R2 = 1 - bestSSE / sum((z - mean(z)).^2);
        result.numPoints = numel(y);
        result.wavenumber = wave;
        result.data = y;
        result.fitWave = linspace(min(wave), max(wave), 1000);
        % Evaluate the requested functional form with the physical parameters.
        result.fitValues = result.B + result.A*result.Gamma_cm1 ./ ...
            ((result.fitWave - result.x0_cm1).^2 + result.Gamma_cm1^2/4);
    
        % Overlay the fit in the spectrum's current axes (hold is already on).
        if scanOverlay
            scanCurveLabel = sprintf(['ScanID %.15g fit: A = %.4g, B = %.4g\n' ...
                'x_0 = %.8f cm^{-1}, \\Gamma = %.5g cm^{-1}, R^2 = %.4f'], ...
                scanFitID, result.A, result.B, result.x0_cm1, result.Gamma_cm1, result.R2);
        else
            scanCurveLabel = sprintf('Lorentzian fit (FWHM = %.4g cm^{-1})', result.FWHM_cm1);
        end
        plot(result.fitWave, result.fitValues, '-', 'Color', scanFitColor, ...
            'LineWidth', 1.5, 'DisplayName', scanCurveLabel);
    
        % Put the formula and fitted constants directly on each spectrum figure.
        % Use a multiline axes title so the annotation does not cover data.
        equationLabel = 'f(x) = B + A\Gamma / [(x-x_0)^2 + \Gamma^2/4]';
        constantsLabel = sprintf('A = %.6g, B = %.6g', result.A, result.B);
        widthLabel = sprintf('x_0 = %.8f cm^{-1}, \\Gamma = %.6g cm^{-1}, R^2 = %.5f', ...
            result.x0_cm1, result.Gamma_cm1, result.R2);
        if ~scanOverlay
            title({plotTitle, equationLabel, constantsLabel, widthLabel}, ...
                'Interpreter', 'tex', 'FontWeight', 'normal');
        end
    
        fprintf('\nLorentzian fit: %s\n', plotTitle);
        fprintf('  %s\n', result.formula);
        fprintf('  A:          %.9g (y-axis units * cm^-1)\n', result.A);
        fprintf('  B:          %.9g (y-axis units)\n', result.B);
        fprintf('  x0:         %.9f cm^-1 (plotted axis)\n', result.x0_cm1);
        fprintf('  Gamma:      %.9g cm^-1 (FWHM, plotted axis)\n', result.Gamma_cm1);
        fprintf('  Peak - B:   %.9g\n', result.amplitude);
        fprintf('  R^2:        %.6f (%d data points)\n', result.R2, result.numPoints);
    
        % Flag a poorly sampled resonance rather than treating it as resolved.
        left = wave(wave <= result.center_cm1);
        right = wave(wave >= result.center_cm1);
        if isempty(left) || isempty(right) || ...
                result.center_cm1 - result.FWHM_cm1/2 < min(wave) || ...
                result.center_cm1 + result.FWHM_cm1/2 > max(wave) || ...
                min(right) - max(left) > result.FWHM_cm1
            warning('Lorentzian for %s: peak/FWHM not well resolved by sampled wavenumbers; interpret with caution.', plotTitle);
        end
    end
end
    