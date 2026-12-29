function cleanName = cleanEnzymeName(name, opts)
%CLEANENZYMENAME Whitelist-based stripping of model bookkeeping suffixes.
%
%   cleanName = cleanEnzymeName(name) strips model bookkeeping suffixes
%   from a reaction/enzyme name so the result is suitable for UniProt
%   protein_name: searches.
%
%   Default whitelist (bookkeeping only):
%     - Trailing parenthetical tokens: (No1), (No2), (No3), (arm), ...
%     - Trailing underscore tokens: _REV, _No1, _No2, _No3
%     - Leading arm_ prefix
%
%   NOT stripped (functional definition, must be preserved):
%     - (ATP), (NAD+), (NADP+), (NADPH), (CoA), (decarboxylating), ...
%     - [NADP+], [NAD+], [NADPH]
%
%   cleanName = cleanEnzymeName(name, opts) accepts:
%     opts.StripSuffixes (cellstr) - additional whitelist entries
%
%   See: docs/superpowers/specs/2026-08-09-oko-plus-homolog-interval-pipeline-design.md
%        section 4.1

    if nargin < 2
        opts = struct();
    end

    if ~isfield(opts, 'StripSuffixes')
        opts.StripSuffixes = {};
    end

    % Strip only the listed bookkeeping suffixes by default.
    % Treat arm_ only as a prefix so that a trailing arm_
    % in a name such as something_arm_ remains intact.
    defaultWhitelist = {
        '(No1)', '(No2)', '(No3)', ...
        '(arm)', '(No1)_reverse', '(No2)_reverse', '(No3)_reverse', ...
        '_REV', '_No1', '_No2', '_No3'
    };

    allSuffixes = [defaultWhitelist(:); opts.StripSuffixes(:)];

    cleanName = strtrim(name);

    % 1. Remove a leading arm_ prefix
    if startsWith(cleanName, 'arm_')
        cleanName = cleanName(5:end);
    end

    % 2. Match the longest suffix first.
    % Sort by decreasing length to handle overlaps.
    % For example, if both reverse and _No1_reverse are allowed,
    % X_No1_reverse becomes X.
    if ~isempty(allSuffixes)
        [~, sortIdx] = sort(cellfun(@length, allSuffixes), 'descend');
        allSuffixes = allSuffixes(sortIdx);
    end

    matched = true;
    while matched
        matched = false;
        for i = 1:numel(allSuffixes)
            suffix = allSuffixes{i};
            if endsWith(cleanName, suffix)
                cleanName = strtrim(cleanName(1:end-length(suffix)));
                matched = true;
                break;
            end
        end
    end

    % 3. Collapse repeated spaces
    cleanName = regexprep(cleanName, '\s+', ' ');
end
