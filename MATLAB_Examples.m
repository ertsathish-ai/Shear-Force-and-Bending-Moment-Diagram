%% Strength of Materials Virtual Lab - MATLAB validation examples
% Run beam_sfd_bmd_matlab.m from the same folder before running this file.
clear; clc;

% 1) Simply supported beam, central 20 kN point load.
R1 = beam_sfd_bmd_matlab(6,200,8e6,[0 0;6 0], ...
    struct('type','point','magnitude',20,'x1',3),12);
fprintf('SS central point load: RA = %.4f kN, RB = %.4f kN, |M|max = %.4f kN.m\n', ...
    R1.reactions(1,2),R1.reactions(2,2),R1.maxAbsM);
assert(abs(R1.reactions(1,2)-10)<1e-3 && abs(R1.reactions(2,2)-10)<1e-3);
assert(abs(R1.maxAbsM-30)<0.05);

% 2) Simply supported beam, 5 kN/m UDL over the full 6 m span.
R2 = beam_sfd_bmd_matlab(6,200,8e6,[0 0;6 0], ...
    struct('type','udl','magnitude',5,'x1',0,'x2',6),12);
fprintf('SS full UDL: RA = %.4f kN, RB = %.4f kN, |M|max = %.4f kN.m\n', ...
    R2.reactions(1,2),R2.reactions(2,2),R2.maxAbsM);
assert(abs(R2.reactions(1,2)-15)<1e-3 && abs(R2.reactions(2,2)-15)<1e-3);
assert(abs(R2.maxAbsM-22.5)<0.1);

% 3) Cantilever, 10 kN downward point load at the free end.
R3 = beam_sfd_bmd_matlab(6,200,8e6,[0 1], ...
    struct('type','point','magnitude',10,'x1',6),12);
fprintf('Cantilever end load: root reaction = %.4f kN, root moment = %.4f kN.m\n', ...
    R3.reactions(1,2),R3.reactions(1,3));
assert(abs(R3.reactions(1,2)-10)<1e-3);
assert(abs(abs(R3.reactions(1,3))-60)<0.1);

disp('Basic MATLAB benchmark checks passed.');
