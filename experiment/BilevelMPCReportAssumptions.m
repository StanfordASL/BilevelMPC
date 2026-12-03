function report = BilevelMPCReportAssumptions(experimentName, law)
    %BILEVELMPCREPORTASSUMPTIONS Print one digest for a finalized experiment.
    % Library construction is silent. Call this once after the physical
    % problem (and any blocked reference basis) is fixed. This reports
    % independently assessed assumptions, not success of the online solver.
    if ~isfield(law, 'diagnostics') || ~isfield(law, 'localLqrCertificate')
        error('BMPC:ExperimentDiagnostics', 'Supply a prepared BilevelMPC law.');
    end

    a = law.diagnostics('assumptions');
    fields = {'H1', 'H2', 'H3', 'Assumption1', 'Assumption2', 'Assumption3Part1', 'Assumption3Part2'};
    statuses = cellfun(@(key)char(a.(key).Status), fields, 'UniformOutput', false);
    allVerified = all(strcmp(statuses, 'verified'));
    if allVerified
        verdict = 'verified';
    else
        verdict = 'incomplete';
    end
    fprintf('[%s assumptions] %s | H1=%s H2=%s H3=%s A1=%s A2=%s A3-1=%s A3-2=%s', char(experimentName), verdict, statuses{:});

    c = law.localLqrCertificate();
    if ~isempty(c)
        fprintf(' | local LQR: alphaL=%.6g gammaL=%.6g gammaReusable=%.6g', c.alphaL, c.gammaL, c.gammaReusable);
    end
    if isfield(law, 'successorValueCertificate')
        % Selected h/hf parameters are distinct from the existential
        % Assumption 3-2 classification. Do not describe the nominal law
        % as enforcing decrease merely because A3-2 is verified.
        t = law.diagnostics('theory');
        selectedCovered = false;
        if isfield(t, 'Certificates') && isfield(t.Certificates, 'Decrease') && ...
                isfield(t.Certificates.Decrease, 'LocalWitnessCoversSelectedRegion')
            selectedCovered = logical(t.Certificates.Decrease.LocalWitnessCoversSelectedRegion);
        end
        fprintf(' | selected alpha=%.6g gamma=%.6g localWitness=%d', t.Stability.alpha, t.Stability.gamma, selectedCovered);
    end
    fprintf('\n');
    report = struct('Experiment', char(experimentName), 'Status', verdict, 'AllVerified', allVerified, 'Assumptions', a);
end
