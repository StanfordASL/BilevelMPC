function request = bmpc_parse_request(method, varargin)
    %BMPC_PARSE_REQUEST Interpret the requested MPC method and its options.
    % h: exact Lyapunov QCQP, hf: feasible construction, M: reference blocking.
    % M may precede or follow h/hf; f must immediately follow h.

    %% A. Canonicalize the requested method and its explicit options.
    name = canonical_method_name(method);
    request = struct();
    % Public Alpha/Gamma are flat, while internal consumers retain the
    % single canonical request.decrease struct. Do not classify the entire
    % user struct as decrease: it may also contain M/preparation/options.
    flatDecrease = struct();
    nestedDecreaseSeen = false;
    flatDecreaseSeen = false;
    % MATLAB name/value pairs are accepted alongside scalar structs and
    % positional M. Normalize them at the public boundary, then apply the
    % exact same per-field duplicate and schema validation as struct input.
    k = 1;
    while k <= numel(varargin)
        item = varargin{k};
        if (ischar(item) && isrow(item) && ~isempty(item)) || ...
                (isstring(item) && isscalar(item) && ~ismissing(item) && strlength(item) > 0)
            if k == numel(varargin)
                error('BMPC:RequestNameValue', ...
                    'Option %s requires a following value.', char(item));
            end
            key = char(item);
            if ~any(strcmp(key, {'M', 'Alpha', 'Gamma', 'solverOptions', ...
                    'qcqpOptions', 'preparation', 'decrease'}))
                error('BMPC:RequestNameValue', ...
                    'Unsupported name/value option %s.', key);
            end
            item = struct();
            item.(key) = varargin{k + 1};
            k = k + 1;  % Consume the value as part of this option.
        end
        if isnumeric(item)
            if isfield(request, 'M')
                error('BMPC:DuplicateRequestOption', ...
                    'Reference basis M was specified more than once.');
            end
            request.M = item;
        elseif isstruct(item) && isscalar(item)
            keys = fieldnames(item);
            for j = 1:numel(keys)
                key = keys{j};
                if any(strcmp(key, {'methods', 'methodSpec'}))
                    error('BMPC:MethodArguments', ...
                        'Specify the Method positionally; methods and methodSpec are not user settings.');
                elseif any(strcmp(key, {'Alpha', 'Gamma'}))
                    if nestedDecreaseSeen
                        error('BMPC:DecreaseArguments', ...
                            'Do not combine flat Alpha/Gamma with legacy decrease.');
                    end
                    if isfield(flatDecrease, key)
                        error('BMPC:DecreaseArguments', ...
                            'Repeated %s setting is ambiguous.', key);
                    end
                    flatDecrease.(key) = item.(key);
                    flatDecreaseSeen = true;
                elseif strcmp(key, 'decrease')
                    % A nested decrease struct is an alternative to flat Alpha/Gamma;
                    % mixing the two forms is ambiguous.
                    if flatDecreaseSeen || nestedDecreaseSeen
                        error('BMPC:DecreaseArguments', ...
                            'Use either flat Alpha/Gamma or legacy decrease, not both.');
                    end
                    request.decrease = item.decrease;
                    nestedDecreaseSeen = true;
                else
                    if isfield(request, key)
                        error('BMPC:DuplicateRequestOption', ...
                            'Option %s was specified more than once.', key);
                    end
                    request.(key) = item.(key);
                end
            end
        else
            error('BMPC:MethodArguments', ...
                'Expected a reference basis, scalar settings struct, or name/value pair.');
        end
        k = k + 1;
    end
    if flatDecreaseSeen
        request.decrease = flatDecrease;
    end

    %% B. Supplying M selects the blocked formulation for P2/h/hf.
    % The explicit *M method names remain supported and canonical. A basis
    % with PH/P1/PC is still rejected by the method-specific screener.
    if isfield(request, 'M')
        switch name
            case 'P2'
                name = 'P2M';
            case 'P2h'
                name = 'P2hM';
            case 'P2hf'
                name = 'P2hfM';
        end
    end
    request.methodSpec = bmpc_method_spec(name);
end

function name = canonical_method_name(value)
    % Each BilevelMPC call selects one MPC method.
    if ~((ischar(value) && isrow(value) && ~isempty(value)) || ...
            (isstring(value) && isscalar(value) && ~ismissing(value) && strlength(value) > 0))
        error('BMPC:SingleMethodRequired', ...
            'Request one Method by a character row or scalar string; call BilevelMPC separately for each controller.');
    end
    name = upper(char(value));
    switch name
        case 'PH'
            canonical = 'PH';
        case 'P1'
            canonical = 'P1';
        case 'P2'
            canonical = 'P2';
        case 'P2M'
            canonical = 'P2M';
        case 'PC'
            canonical = 'PC';
        case 'P2H'
            canonical = 'P2h';
        case {'P2HM', 'P2MH'}
            canonical = 'P2hM';
        case 'P2HF'
            canonical = 'P2hf';
        case {'P2HFM', 'P2MHF'}
            canonical = 'P2hfM';
        case {'P2HAT', 'P2HATM'}
            error('BMPC:MethodMigration', ...
                '%s is retired. Use P2h/P2hM for exact QCQP or P2hf/P2hfM for feasible construction.', char(value));
        otherwise
            error('BMPC:Methods', 'Unknown Method %s. Use h or hf and optional M; f must immediately follow h.', char(value));
    end
    name = canonical;
end

function spec = bmpc_method_spec(name)
    %BMPC_METHOD_SPEC Classify an MPC method by formulation and reference blocking.
    name = char(name);
    switch name
        case 'PH'
            family = 'hierarchical';
            policy = 'reuse-lower';
        case 'P1'
            family = 'bilevel';
            policy = 'original-lower';
        case {'P2', 'P2M'}
            family = 'reduced';
            policy = 'original-lower';
        case 'PC'
            family = 'centralized';
            policy = 'direct-input';
        case {'P2h', 'P2hM'}
            family = 'exact';
            policy = 'original-lower';
        case {'P2hf', 'P2hfM'}
            family = 'feasible';
            policy = 'original-lower';
        otherwise
            error('BMPC:MethodSpec', 'Expected one canonical Method name, got %s.', name);
    end
    exact = strcmp(family, 'exact');
    feasible = strcmp(family, 'feasible');
    stabilizing = exact || feasible;
    blocked = any(strcmp(name, {'P2M', 'P2hM', 'P2hfM'}));
    requiresInverse = any(strcmp(family, {'reduced', 'exact', 'feasible'}));
    spec = struct('name', name, ...
        'family', family, 'trackingPolicy', policy, ...
        'blocked', blocked, 'stabilizing', stabilizing, ...
        'exact', exact, 'feasible', feasible, 'requiresInverse', requiresInverse);
end
