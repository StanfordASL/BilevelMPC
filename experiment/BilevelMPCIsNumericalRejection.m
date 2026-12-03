function expected = BilevelMPCIsNumericalRejection(err)
    %BILEVELMPCISNUMERICALREJECTION Classify known solver rejection only.
    % Programming errors, wrong dimensions and invalid mathematical contracts
    % are never converted into missing samples or failed SQP initializations.
    expected = any(strcmp(err.identifier, {'BMPC:P1LowerQP', ...
        'BilevelMPC:LowerQPSolveFailed', 'BilevelMPC:ReducedQPSolveFailed', ...
        'BilevelMPC:CentralQPSolveFailed', 'BMPC:DeltaNNLS', 'BMPC:DeltaDualQP'}));
end
