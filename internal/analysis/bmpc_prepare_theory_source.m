function theorySource = bmpc_prepare_theory_source(steady, terminal, solverHessian, stability, solverSettings, successorValueService, cert)
    %BMPC_PREPARE_THEORY_SOURCE Collect prepared mathematical diagnostics.
    % Includes steady-state optimality, terminal design, numerical Hessian,
    % and available Lyapunov level-set certificates.
    theorySource = struct('steady', steady, 'terminal', terminal, ...
        'solverHessian', solverHessian, 'decreaseContract', [], ...
        'stability', stability, 'solverSettings', solverSettings);
    % Include the numerical tolerances used in the prepared formulation.
    if ~isempty(successorValueService)
        theorySource.certificate = successorValueService.certificate;
        theorySource.localFeasibilityRatio = successorValueService.ratio;
        theorySource.localDecreaseMinEigenvalue = successorValueService.decreaseMin;
        kind = 'constrained-successor-value';
        if ~isempty(cert)
            kind = 'local-domain-constrained-successor';
            % Local-domain proof and the successor certificate remain distinct.
            theorySource.decreaseContract = bmpc_decrease_certificate_contract(kind, ...
                stability.alpha, successorValueService.certificate.rho / 2, successorValueService.certificate.P, cert.valueMatrix);
        else
            theorySource.decreaseContract = bmpc_decrease_certificate_contract(kind, ...
                stability.alpha, successorValueService.certificate.rho / 2, successorValueService.certificate.P);
        end
    end
end

function report = bmpc_decrease_certificate_contract(kind, alpha, gamma, valueMatrix, localProofMatrix)
    %BMPC_DECREASE_CERTIFICATE_CONTRACT Distinguish value and feasibility levels.
    % The Lyapunov level set and successor-feasibility ellipsoid may differ.
    % These coefficients describe a prepared certificate, not an online proof.
    allowed = {'local-quadratic', 'constrained-successor-value', ...
        'local-domain-constrained-successor'};
    assert(any(strcmp(kind, allowed)) && isnumeric(alpha) && isscalar(alpha) && ...
        isfinite(alpha) && alpha > 0 && isnumeric(gamma) && isscalar(gamma) && ...
        isfinite(gamma) && gamma > 0, ...
        'BMPC:DecreaseCertificate', 'Invalid decrease certificate scope or level.');
    assert(isnumeric(valueMatrix) && isreal(valueMatrix) && ...
        size(valueMatrix, 1) == size(valueMatrix, 2) && ...
        ~isempty(valueMatrix) && all(isfinite(valueMatrix(:))), ...
        'BMPC:DecreaseCertificate', 'Certificate matrix is invalid.');
    P = .5 * (valueMatrix + valueMatrix');
    assert(min(eig(P)) > 0, 'BMPC:DecreaseCertificate', ...
        'A positive definite prepared matrix is required.');
    localP = [];
    feasibleP = [];
    if strcmp(kind, 'local-quadratic')
        assert(nargin < 5 || isempty(localProofMatrix), ...
            'BMPC:DecreaseCertificate', 'Local quadratic certificate has no separate ellipsoid.');
        localP = P;
    else
        feasibleP = P;
        if strcmp(kind, 'local-domain-constrained-successor')
            assert(nargin >= 5 && isnumeric(localProofMatrix) && ...
                isequal(size(localProofMatrix), size(P)) && ...
                isreal(localProofMatrix) && all(isfinite(localProofMatrix(:))), ...
                'BMPC:DecreaseCertificate', 'Local hf must retain the distinct local LQR matrix.');
            localP = .5 * (localProofMatrix + localProofMatrix');
            assert(min(eig(localP)) > 0, 'BMPC:DecreaseCertificate', ...
                'Local proof matrix is not positive definite.');
        elseif nargin >= 5 && ~isempty(localProofMatrix)
            error('BMPC:DecreaseCertificate', ...
                'Global successor-value certificate must not import a local proof.');
        end
    end
    report = struct('Schema', 'BMPC-DecreaseCertificate-v1', ...
        'Kind', kind, 'Alpha', alpha, 'Gamma', gamma, ...
        'LocalQuadraticMatrix', localP, 'FeasibilityEllipsoidMatrix', feasibleP, ...
        'SolverGuarantee', 'accepted-steps-only', ...
        'PhysicalPostcheck', true, 'LowerService', 'BmpcService_QP_OriginalLower');
    if strcmp(kind, 'local-quadratic')
        report.DecreaseValue = 'certified-local-quadratic';
        report.CapEvidence = 'analytic-local-LQR-value';
        report.DomainMeaning = 'certified local LQR sublevel';
    else
        report.DecreaseValue = 'original-constrained-lower-value';
        report.CapEvidence = 'certified-dual-lower-bound';
        report.DomainMeaning = 'constrained successor-value decrease plus local feasibility ellipsoid';
        if strcmp(kind, 'local-domain-constrained-successor')
            report.DomainMeaning = 'certified local LQR sublevel AND constrained successor-value decrease';
        end
    end
end
