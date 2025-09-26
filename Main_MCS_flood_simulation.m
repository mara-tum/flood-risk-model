%% Flood simulation 
%{
---------------------------------------------------------------------------
*Created by:                Date last modified :
 Mara Ruf                   September 2025

*E-Mail: 
 mara.ruf@tum.de

*University: 
 ERA Group, Technische Universität München
---------------------------------------------------------------------------
Inputs:
    - discharge time series of flood scenarios 
    - water level time series of flood scenarios 
    - discharge distribution vector between river segemnts in a section (plus thresholds)
    - water level - volume relationship in detention basin
    - water level - discharge relationship river segments
    - segment lengths
    - crest heights
    - dike body height
    - type of longitudinal segments
    - impact zone numbers
    - floor elevation river segments
    - volumen-elevation relationship
    - limit discharge dike bottom
    - limit discharge dike crest
    - tranlation vector wave propagation
    - attenuation vector
    - fragility function
    - maximum inundation volume
    - volume damage relationship
    - volume damage water level relation river sections
    - uncertainty in fragility function (upper and lower bound) b_u b_o und xb
    - limits of beta distributions

Outputs:
    - flood damage 
    - flood volume
    - number of dike breaches
%}
clear;

p_text={'sim_Basin1'};
for polder=1:2
    clearvars -except polder p_text

    event_q_all=load('input_hydrology/event_q_ohneFP').event_q; % flood scenarios: discharge data
    event_w_all=load('input_hydrology/event_w_ohneFP').event_w; % flood scenarios: water level data
    [duration,~]=cellfun(@size,event_q_all(:,1)); % duration of each flood scenario

    %---- Specifiy your simulation parameters:
    NN=1:3; % Scenarios that should be simulated (subset of n_event)
    n_simA=2; % Number of aleatory model runs (repetitions of length(NN) scenarios)
    n_simE=5; % Number of epistemic model runs (second level)
    ua=3; % uncertainty handling: 1: hierarchical Sampling  2:all-at-a-time sampling    3:no uncertainties, MEAN   4:no uncertainties, MODE
    %----

    stext=string(p_text);% Name for saving purposes)
    n_event=72; % Total number of flood scenarios
    n_qs=892; % Number of river sections
    n_sim =n_simA*n_simE; % Total number of Monte Carlo samples (MCS)
    n_sec=3600; % Seconds per time interval
    PO=5; % Detention basin, 5: Riedensheim
    pb=0; % Location at Danube: 0:North, 1:South

    % this loop checks if simulation should be carried out with or without
    % detention basin (polder)
    if polder==1
        P=[];
        ptext='ohneFP';
    else
        P=PO;
        ptext='mitFP';
    end

    %---- Detention basin specifications (partly confidential -> zeros inserted)
    qs_fp_all=[0 0 0 0 216 0 0 0 0]; % Location of detention basin: zeros inserted for all basins besides Riedensheim
    qs_fp=qs_fp_all(P);
    n_fp=length(qs_fp);
    A=zeros(n_event,length(qs_fp_all),n_sim); % For anaysis puproses
    ueberreg=[0 0 0 0 0 0 0 0 0];
    %----

    load('input_hydrology/q_ant') % Discharge distribution over river segments
    load('input_hydrology/q_share') % Discharge distribution over river segments
    load('input_all/wv_rel_fp.mat') % Water level - Volume relationship in detention basin
    load('input_all/stage-discharge-interp.mat') % Water level - discharge relationship river segments

    % Attenuation vector
    Z1=[zeros(1,153),repmat(14,1,187-154),repmat(19,1,596-187),repmat(22,1,893-596)]; % Segment-specific attenuation vector
    Z0=[zeros(1,11),repmat(2,1,50-12),repmat(9,1,207-50),repmat(11,1,415-207),repmat(12,1,695-415),repmat(13,1,798-695),repmat(14,1,893-798)]; % Generic attenuation vector

    % Load model inputs
    load('input_all/breite.mat') % Segemnt lengths
    h_krone=load('input_all/hk.mat').hk; % Crest heights
    load('input_all/hb.mat') % Dike body height
    load('input_all/type.mat') % Type of loongitudinal segments
    load('input_all/wzone.mat') % Impact zone numbers
    load('input_all/sohlhoehe.mat') % Floor elevation river segments
    load('input_all/ve_rel.mat') % Volumen-Elevation relationship
    load('input_all/q_dike.mat') % Limit discharge dike bottom
    load('input_all/q_grenz.mat') % Limit discharge dike crest
    load('input_all/vel_vec_3.mat') % Tranlation vector wave propagation
    load('input_all/p_breach_neu.mat') % Fragility function dike breach
    load('input_all/h_rueck.mat') % Max inundation volume
    load('input_all/vd_rel.mat') % Volume damage relationship
    load('input_all/vd_rel_innen.mat') % Volume damage water level relation river sections


    % Formatting of model inputs: 1-left river side, 2-right river side
    ls_b{1,1}=b(1:n_qs,:);
    ls_b{1,2}=b(n_qs+1:(2*n_qs),:);
    ls_type{1,1}=type(1:n_qs,:);
    ls_type{1,2}=type(n_qs+1:(2*n_qs),:);
    clear type
    wzone=wzone+1;
    ls_wzone{1,1}=wzone(1:n_qs,:)';
    ls_wzone{1,2}=wzone(n_qs+1:(2*n_qs),:)';
    ls_hs{1,1}=hs(1:n_qs,:)';
    ls_hs{1,2}=hs(n_qs+1:(2*n_qs),:)';
    clear hs
    n_time=max(duration); % Longest flood scenario
    b=cell(1,2);
    b{1,1}=repmat(ls_b{1,1}.',n_time,1);
    b{1,2}=repmat(ls_b{1,2}.',n_time,1);
    hk=cell(1,2);
    hk{1,1}=h_krone(1:n_qs,1);
    hk{1,2}=h_krone(n_qs+1:end,1);
    hb_U=cell(1,2); % initialized for dike builing hight with uncertainties sampled
    clear h_krone

    %---- If interested in simulation with detention bsain only (no dike
    %breach and overtopping): uncomment this
    % ls_type{1,1}(:,1)='Boeschung'; %-> only detention basin, no dike breach!!!!!!!!!
    % ls_type{1,2}(:,1)='Boeschung';
    %----

    % Initialize working variables
    resistance_breach=cell(1,n_event); % Breach resistance
    event_w=cell(1,2); % Water level
    event_q=cell(1,2); % Discharge
    upd_event_q=cell(1,2); % Discharge after dynamic updating
    t_b=cell(1,2); % Breach time step
    q_b=cell(1,2); % Breach segment
    ib=cell(1,2); % Indices, at which segemnts == dike
    ib{1}=find(ls_type{1,1}~="Boeschung"&ls_type{1,1}~="RHR"&ls_type{1,1}~="SHD"&ls_type{1,1}~='SHDR');
    ib{2}=find(ls_type{1,2}~="Boeschung"&ls_type{1,2}~="RHR"&ls_type{1,2}~="SHD"&ls_type{1,1}~='SHDR');
    ib2{1}=find(ls_type{1,1}~="Boeschung"&ls_type{1,1}~="RHR"&ls_type{1,1}~="SHD");
    ib2{2}=find(ls_type{1,2}~="Boeschung"&ls_type{1,2}~="RHR"&ls_type{1,2}~="SHD");
    ls_state_initial=cell(1,2); % Initial Segment state (failure possible, not possible)
    state_breach=cell(1,2); % Breach state matrix
    state_over=cell(1,2); % Overtopping state matrix
    ls_volumen_breach=cell(1,2); % Breaching volumes
    ls_volumen_cum=cell(1,n_event); % Aggregierted volume (temporal sum)
    z_volumen=cell(1,n_event); % cumulated volume in inundation zone
    b_rnd=cell(1,n_event); % Breach width
    bi=cell(n_event,n_sim); % Matrix in which information about breach segments is stored (Column1:Segment number, Column2:time insatnce, column3:river side)
    bi2=cell(n_event,n_sim);% Matrix in which information about overtopping segments is stored (Column1:Segment number, Column2:time insatnce, column3:river side)
    bi_all=cell(n_event,n_sim);% Matrix in which information about breach and overtopping segments is stored (Column1:Segment number, Column2:time insatnce, column3:river side)
    w_max_all=cell(n_event,1);

    % Abflussberechnung
    func_breach=@(b,w,k,h,mu_s,wzh)1.71.*mu_s.*b.*max(min(w-k+h,w-wzh),0).^1.5; % Formel Ausfluss Brechen:  Polemi: Broad crested Weir formula mit ergänzung durch den ABflusskoeffizienten (da seitlicher deich und kein Wehr)
    func_over=@(b,w,k,mu_s,wzh)1.71.*mu_s.*b.*max(min(w-k,w-wzh),0).^1.5; % Formel Ausfluss Überströmen Polemi: Broad crested Weir formula mit ergänzung durch den ABflusskoeffizienten (da seitlicher deich und kein Wehr)

    % Uncertainty analysis:
    load('UA/Frag_Grenzen.mat') % uncertainty in fragility function (upper and lower bound) b_u b_o und xb
    load('UA/Grenzen.mat') % Limits of beta distributions
    dist=cell(14,1);
    X_rand=cell(14,1);
    X_mean=[0.5 0 0 0.96 3.9 0.7 1 1.04 1.35 1 1.04 1.48 1 1.05];
    X_mode=[0.5 0 0 1 3.77 0.72 1 1 1.3 1 1 1.3 1.01 1];

    % Parameters of distributions
    dist{1} =makedist('Beta','a',3,'b',3);
    G(1,1)=0; G(1,2)=1; % Fragility function
    dist{2} =makedist('Beta','a',7.5,'b',7.5); % Water level discharge relationship
    G(2,1)=-0.3; G(2,2)=0.3;
    dist{3} =makedist('Beta','a',7.5,'b',7.5); % Crest height
    G(3,1)=-0.2; G(3,2)=0.2;
    dist{4} =makedist('Beta','a',12,'b',4.5);  % Breach height
    G(4,1)=0.2; G(4,2)=1.25;
    dist{5}  = makedist('Beta','a',3,'b',10.5); % Breach width distribution
    G(5,1)=3.3; G(5,2)=6;
    dist{6} = makedist('Beta','a',5,'b',3.7); % discharge coefficient mu
    G(6,1)=0.3; G(6,2)=1;
    dist{7}  = makedist('Beta','a',20,'b',20); % VE relationship
    G(7,1)=0.5; G(7,2)=1.5;
    dist{8}  = makedist('Beta','a',4.45,'b',10); % Maximum outflow volume
    G(8,1)=0.7; G(8,2)=1.8;
    dist{9}  = makedist('Beta','a',2.7,'b',5); % Buiseness interruption factor
    G(9,1)=1.0; G(9,2)=2;
    dist{10}  =makedist('Beta','a',10,'b',10); % VD relationship
    G(10,1)=0.4; G(10,2)=1.6;
    dist{11} =makedist('Beta','a',3.4,'b',10.7); % Construction costs detention basin
    G(11,1)=0.8; G(11,2)=1.8;
    dist{12}  = makedist('Beta','a',2.08,'b',10); % indirect damage factor
    G(12,1)=1; G(12,2)=3.8;
    dist{13}  = makedist('Beta','a',15,'b',10); % E-D relation river segments
    G(13,1)=0.1; G(13,2)=1.6;
    dist{14}  = makedist('Beta','a',2.7,'b',5); % Limit discharge
    G(14,1)=0.8; G(14,2)=1.5;

    seed=1; % Um Zufälligkeit replizierbar zu machen
    rng(seed)

    if ua==1 % UA hierarchical sampling
        for i=1:length(G)
            X_rand{i,1}=repmat(repelem(repmat(G(i,1),1,n_simE)+random(dist{i},1,n_simE).*(G(i,2)-G(i,1)),1,n_simA),n_event,1);
        end
    elseif ua==2% UA all-at-a-time sampling
        for i=1:length(G)
            X_rand{i,1}=repmat(G(i,1),n_event,n_simA)+random(dist{i},n_event,n_simA).*(G(i,2)-G(i,1));
        end
    elseif ua==3% without UA - with mean values
        for i=1:length(G)
            X_rand{i,1}=X_mean(i)*ones(n_event,n_simA*n_simE);
        end
    else % with UA - with Mode
        for i=1:length(G)
            X_rand{i,1}=X_mode(i)*ones(n_event,n_simA*n_simE);
        end
    end

    %---- MONTE CARLO SIMULATION ---
    for n=NN
        disp(['Event Nr. ', num2str(n),'/', num2str(n_event),' ', ptext])

        n_time=duration(n);

        % Initialize working variables
        ls_volumen_cum{1,n}=cell(n_sim,2);
        z_volumen{1,n}=zeros(n_sim,max(wzone));
        resistance_breach{1,n}=cell(n_sim,2); %Segmentwiderstände Brechen
        b_rnd{1,n}=cell(n_sim,2);
        w_max_all{n,1}=zeros(n_qs,n_sim);

        for m=1:n_sim

            seed=n*100000+m; % Fix random seed
            rng(seed);

            % Initialize working variables
            event_q{1,1}=event_q_all{n,1};
            event_q{1,2}=event_q_all{n,2};
            event_w{1,1}=event_w_all{n,1};
            event_w{1,2}=event_w_all{n,2};
            wz_h=zeros(n_time,n_qs*2);

            %---- Uncertainty analysis: follwoing section adds/multiplies sampled uncertaintie factors
            p_breach=[xb X_rand{1}(n,m)*b_o+(1-X_rand{1}(n,m))*b_u];
            hk_U{1,1}(:,1)=hk{1,1}(:,1)+repmat(X_rand{3}(n,m),size(hk{1,1}));
            hk_U{1,2}(:,1)=hk{1,2}(:,1)+repmat(X_rand{3}(n,m),size(hk{1,2}));
            hb_U{1,1}(:,1)=hb(1:n_qs,1)+repmat(X_rand{4}(n,m),size(hk{1,1}));
            hb_U{1,2}(:,1)=hb(n_qs+1:end,1)+repmat(X_rand{4}(n,m),size(hk{1,2}));
            mu_b=X_rand{5}(n,m);
            mu_s=X_rand{6};
            ve_rel_U=ve_rel;
            for i=1:n_qs
                if ~isnan(ve_rel_U{1,1}{1,i})
                    ve_rel_U{1,1}{1,i}(:,2)=ve_rel{1,1}{1,i}(:,2).*X_rand{7}(n,m);
                end
                if ~isnan(ve_rel_U{1,2}{1,i})
                    ve_rel_U{1,2}{1,i}(:,2)=ve_rel{1,2}{1,i}(:,2).*X_rand{7}(n,m);
                end
            end
            h_rueck_U=X_rand{8}(n,m)*h_rueck;
            %----

            % Sample dike resistances
            resistance_breach{1,n}{m,1}=calc_breach_res2(hk_U{1,1},p_breach); % Widerstand Brechen links          % NEUE FRAGILITÄTSKUVE
            resistance_breach{1,n}{m,2}=calc_breach_res2(hk_U{1,2},p_breach); % Widerstand Brechen rechts

            % check river segemnts against breaching and overtopping
            for s=1:2 % both river sides (1 left, 2 right)
                ls_state_initial{1,s}=zeros(n_time,n_qs);
                ls_volumen_cum{1,n}{m,s}=zeros(1,n_qs);
                ls_volumen_breach{1,s}=zeros(n_time,n_qs);

                % Test against breaching
                state_breach{s}=zeros(n_time,n_qs);
                state_breach{s}(:,ib{s})=bsxfun(@gt,event_w{1,s}(:,ib{s}),resistance_breach{1,n}{m,s}(1,ib{s})); % compares dike resistance against maximum water level
                state_breach{s}=double(cumsum(state_breach{s},1)==1); % finds first time instance t_1 at which w>r
                state_breach{s}=update_breach_state(state_breach{s}); % updates all entries t_1+1:end as breached
                state_breach{s}(state_breach{s}==1)=2; % stores segment state: 0:working 2: breached

                upd_event_q{1,s}=event_q{1,s}; % initializes variable

                % Samples breach width
                b_rnd{1,n}{m,s}=lognrnd(mu_b,0.86,[1 n_qs]); % Distribution taken from Vorogushyn [2008]
                b_rnd{1,n}{m,s}=min(b_rnd{1,n}{m,s},ls_b{1,s}.'); % No breach larger than segment width
                b_rnd{1,n}{m,s}(b_rnd{1,n}{m,s}>400)=400; % no breach larger than 400m
                b_rnd{1,n}{m,s}(b_rnd{1,n}{m,s}<3)=3; % no breach smaller than 400m
            end

            % Identify all possibly faiiled segemnts based on state_breach
            % matrix
            [vall,idxl]=find(cumsum(state_breach{1},1)==2); % time step of inital breach left
            [valr,idxr]=find(cumsum(state_breach{2},1)==2); % time step of inital breach right
            [~,idxa,idxb]=intersect(idxl,idxr);  % both segemnts fail in a section
            [r1,~,~]=find(vall(idxa)<valr(idxb));  % left breaches first
            [r2,~,~]=find(vall(idxa)==valr(idxb)); % both breach at the same time
            [r3,~,~]=find(vall(idxa)>valr(idxb)); % right breaches first
            r=randi([1, 2], length(r2),1); % if both breach at same time: random selection of right or left
            posl=setdiff(idxl,idxr); % only left side breaches
            posr=setdiff(idxr,idxl); % only right side breaches
            ls_state_initial{1,1}(:,idxl(idxa(r1)))= max(state_breach{1}(:,idxl(idxa(r1))),ls_state_initial{1,1}(:,idxl(idxa(r1)))); % left breach saved, since it breaches first
            ls_state_initial{1,1}(:,idxl(idxa(r2(r==1))))= max(state_breach{1}(:,idxl(idxa(r2(r==1)))),ls_state_initial{1,1}(:,idxl(idxa(r2(r==1))))); % choose random side
            ls_state_initial{1,1}(:,posl)=max(state_breach{1}(:,posl),ls_state_initial{1,1}(:,posl)); % left breach saved, only left breaches
            ls_state_initial{1,2}(:,idxr(idxb(r3)))= max(state_breach{2}(:,idxr(idxb(r3))),ls_state_initial{1,2}(:,idxr(idxb(r3)))); % right breach saved, since it breaches first
            ls_state_initial{1,2}(:,idxr(idxb(r2(r==2))))= max(state_breach{2}(:,idxr(idxb(r2(r==2)))),ls_state_initial{1,2}(:,idxr(idxb(r2(r==2))))); % choose random side
            ls_state_initial{1,2}(:,posr)=max(state_breach{2}(:,posr),ls_state_initial{1,2}(:,posr)); % right brecah saved, only right breaches

            for s=1:2 % both sides
                buffer=ls_state_initial{1,s};
                buffer=double(cumsum(buffer,1)==2); % identify fist time instance of breaching
                [t_b{1,s}, q_b{1,s}]=find(buffer==1); % store time instance and segemnt of breaching
            end

            % identify and sort possible breaches
            bi{n,m}=[q_b{1,1} t_b{1,1} ones(length(q_b{1,1}),1); q_b{1,2} t_b{1,2} ones(length(q_b{1,2}),1).*2]; % bi is a summary matrix-> columns: 1:segment number 2:time instance 3:river side
            bi{n,m}=sortrows(bi{n,m},1); % sorted based on segment number

            clear_array=[]; % vector initialized, in which segemnts are saved which do NOT breach due to upstream breaches that reduce river discharge

            % Test segments against overtopping
            for s=1:2
                state_over{1,s}=zeros(n_time,n_qs); % cell array with time steps and overtopping segments  -> 1 overtopping, 0 no overtopping
                state_over{1,s}(:,ib2{s})=bsxfun(@gt,event_w{1,s}(:,ib{s}),hk_U{1,s}(ib{s},1).'); % state 0: no overtopping, state 1: overtopping, if w>crest height
                buffer=state_over{1,s};
                buffer=double(cumsum(buffer,1)==1); % first overtopping time step
                [t_b{1,s}, q_b{1,s}]=find(buffer==1); % time instance and segemnt of overtopping
            end
            bi2{n,m}=[q_b{1,1} t_b{1,1} ones(length(q_b{1,1}),1); q_b{1,2} t_b{1,2} ones(length(q_b{1,2}),1).*2]; % bi2  has same structure as bi
            bi_all{n,m}=[[bi{n,m},ones(size(bi{n,m},1),1),ones(size(bi{n,m},1),1).*n_time];[bi2{n,m},zeros(size(bi2{n,m},1),1),ones(size(bi2{n,m},1),1).*n_time]]; % adds a forth column indication breach (1) or overtpping (0)
            bi_all{n,m}=sortrows(bi_all{n,m},1);  % adds fifth column with maximum end point of outflow

            if ~isempty(bi_all{n,m}) % checks if overtopping or breaching happend anywhere
                q=0; % counter for breaches/overtopping
                np=0; % counter for detention basins
                bi_p=[bi_all{n,m}(:,1) zeros(size(bi_all{n,m}(:,1))); qs_fp.' ones(size(qs_fp.'))]; % adds detention basin
                bi_p=sortrows(bi_p);

                for qq=1:size(bi_p,1) % iterates over all segemnts (dike failure and detention absins, ordered from upstream to downstrea)
                    if bi_p(qq,2)==1 % if this is a possible detention basin activation
                        np=np+1;
                        [upd_event_q,A(n,P(np),m),t_fp]=p2_polder_akt(upd_event_q,event_w,q_ant,q_share,vel_vec,ueberreg,P,np,wv_rel,pb); % this is a function that models the detention activation and downstream updating, not provided due to confidential reasons
                        if A(n,P(np),m)~=0 % A==0 -> no detention basin activation, A>0 -> denetion basin was activated
                            for s=1:2
                                buf4=update_w_from_q(p_interp,s,upd_event_q{1,s},n_qs,ls_hs{s},X_rand{2}(n,m)); % Updates water level downstream
                                event_w{1,s}(t_fp:duration(n),qs_fp(np):n_qs)=buf4(t_fp:duration(n),qs_fp(np):n_qs); % Updates water level downstream
                            end
                        end
                    else % if this is a possible dike breach/overtopping
                        q=q+1;
                        s=bi_all{n,m}(q,3); % river side
                        probe=1; % if probe==1: breach, probe==0: no Bruch of Segment

                        if bi_all{n,m}(q,4)==1 % If we are dealing with a possible breach
                            if event_w{1,s}(bi_all{n,m}(q,2),bi_all{n,m}(q,1))<resistance_breach{1,n}{m,s}(1,bi_all{n,m}(q,1)) % if==1: breach as initally (without upstream reduction) does not happen
                                [t_break,~]=find(event_w{1,s}(:,bi_all{n,m}(q,1))>resistance_breach{1,n}{m,s}(1,bi_all{n,m}(q,1)),1); % t_break: first time insatnce at which w>r
                                if isempty(t_break) % this segment does not breach due to upstream reduction
                                    probe=0; % indicator for no breach
                                    clear_array=[clear_array q]; % running array that stores all segments that dont fail due to uptream reduction
                                else % breaching happens
                                    probe=1; % indicator for  breach/overtopping
                                    bi_all{n,m}(q,2)=t_break; % Update breach time instance
                                end
                            end

                        else % If we are dealing with a possible overtopping
                            if event_w{1,s}(bi_all{n,m}(q,2),bi_all{n,m}(q,1))<hk_U{1,s}(bi_all{n,m}(q,1),1) % if==1: overtopping as initally (without upstream reduction) does not happen
                                [t_break,~]=find(event_w{1,s}(:,bi_all{n,m}(q,1))>hk_U{1,s}(bi_all{n,m}(q,1),1),1); % t_break: first time insatnce at which w>crest height
                                if isempty(t_break) % this segment does not overtop due to upstream reduction
                                    probe=0; % indicator for no overtopping
                                    clear_array=[clear_array q];  % running array that stores all segments that dont fail due to uptream reduction
                                else % es kommt in dem Segment zu overtopping
                                    probe=1; % indicator for breach/overtopping
                                    bi_all{n,m}(q,2)=t_break; % Update overtopping time instance
                                end
                            end
                        end

                        if probe==1 % segemnt stil breaches/overtops (after considering possible upstream reductions)
                            if bi_all{n,m}(q,4)==0 % overtopping segment, the following part makes sure that overtopping ends as soon as breaching happens (if segemnt also breaches)
                                if q~=1 % first segemnt of the list
                                    a=0; % a==0: only breaching , a>0: overtopping segment breaches too.
                                    if q==2 % second segemnt of the list
                                        if bi_all{n,m}(q-1,1)==bi_all{n,m}(q,1) && ~ismember(q-1,clear_array) && bi_all{n,m}(q-1,3)==bi_all{n,m}(q,3)
                                            a=1;
                                        end
                                    elseif bi_all{n,m}(q-1,1)==bi_all{n,m}(q,1) && ~ismember(q-1,clear_array) && bi_all{n,m}(q-1,3)==bi_all{n,m}(q,3) % Checks if the same segemnt breaches too
                                        a=1;
                                    elseif bi_all{n,m}(q-2,1)==bi_all{n,m}(q,1) && ~ismember(q-2,clear_array) && bi_all{n,m}(q-2,3)==bi_all{n,m}(q,3) % Checks if the same segemnt breaches too
                                        a=2;
                                    end

                                    if a~=0
                                        if bi_all{n,m}(q-a,2)<=bi_all{n,m}(q,2)% Overtopping happens after breaching
                                            clear_array=[clear_array q]; % no overtopping, only breaching
                                            probe=0;
                                        else % overtopping before breaching
                                            bi_all{n,m}(q,5)=bi_all{n,m}(q-a,2)-1; % temporal end overtopping is one before breaching starts
                                        end
                                    end
                                end
                            end
                            if probe==1 % checks if breaching/overtopping still happens
                                n_t= bi_all{n,m}(q,5); % duration of breaching/overtopping process

                                %---- the following calculates the discharge vector (from river into hinterland)
                                discharge=zeros(n_t-bi_all{n,m}(q,2)+1,1); % Initialization of Inundation discharge into hinterland
                                zone=ls_wzone{1,s}(bi_all{n,m}(q,1)); % affected impact zone
                                wzi=find(ls_wzone{1,bi_all{n,m}(q,3)}==zone); % indices of all segments along impact zone
                                buf=bi_all{n,m}; % copy of bi_all -> all segments that breach in this same impact zone will be stored here
                                buf(buf(:,3)~=s,1)=0; % set all segemnts of other river side to zero (other impact zone)
                                if ~isempty(clear_array) % check if segments of impact zone are already identified as non-breached/overtopped after upstream reduction
                                    buf(clear_array,1)=0; % remove those segments
                                end
                                iii=intersect(wzi, buf(buf(:,1)<=bi_all{n,m}(q,1),1)); % identifies upstream failed segemnts in impact zone
                                v_max_rueck=max(h_rueck_U(iii+n_qs*(s-1))); % gets maximum inundation volume in that impact zone
                                wz_v=zeros(n_t-bi_all{n,m}(q,2)+1,1); % inundation volume, is initialized newly for every failed segemnt in impact zone
                                wz_v(1)=sum(ls_volumen_breach{1,s}(:,iii),'all'); % inundation volume at the beginning in affected impact zone is sum of flood volume of upstream failed segemnt in same impact zone
                                wz_v_0=wz_v(1);

                                w_interp=zeros(length(iii),1); % interpolates water elevation in impact zone
                                for indi=1:length(iii) % loop calculatesinundation elevation for all upstream failed segemnts in same impact zone based on volume at time step 1
                                    if wz_v(1)~=0 % if there is v=0 volume, no interpolation should be performed
                                        w_interp(indi,1)=interp1(ve_rel_U{1,s}{1,iii(indi)}(:,2),ve_rel_U{1,s}{1,iii(indi)}(:,1),wz_v(1,1), 'linear','extrap');
                                    end
                                end
                                wz_h(bi_all{n,m}(q,2):end,bi_all{n,m}(q,1)+n_qs*(s-1))=min(w_interp); % lowest water level in impact zone is used

                                for t=bi_all{n,m}(q,2):n_t % loops over all time steps from breaching/overtopping until expected end of process
                                    if wz_v(max(t-bi_all{n,m}(q,2),1),1)<v_max_rueck % makes sure that water does not exceed maximum inundation volume of affected segment (otherwise, backwater effects happen)
                                        if event_w{1,s}(t,bi_all{n,m}(q,1))>wz_h(t,bi_all{n,m}(q,1)+n_qs*(s-1)) % water level in river is higher than in hinterland
                                            if bi_all{n,m}(q,4)==1 % breaching
                                                discharge(t-bi_all{n,m}(q,2)+1,1)=func_breach(b_rnd{1,n}{m,s}(bi_all{n,m}(q,1)),event_w{1,s}(t,bi_all{n,m}(q,1)),hk_U{1,s}(bi_all{n,m}(q,1)),hb_U{1,s}(bi_all{n,m}(q,1)),mu_s(n,m),wz_h(t,bi_all{n,m}(q,1))); % potentially maximum discharge
                                                discharge(t-bi_all{n,m}(q,2)+1,1)=min(discharge(t-bi_all{n,m}(q,2)+1,1),max(upd_event_q{1,s}(t,bi_all{n,m}(q,1))-q_g(bi_all{n,m}(q,1)+(s-1)*n_qs,1)*X_rand{14}(n,m),0)); % accounts for limit discharge in river
                                            else % overtopping
                                                discharge(t-bi_all{n,m}(q,2)+1,1)=func_over(b{1,s}(t,bi_all{n,m}(q,1)),event_w{1,s}(t,bi_all{n,m}(q,1)),hk_U{1,s}(bi_all{n,m}(q,1)),mu_s(n,m),wz_h(t,bi_all{n,m}(q,1))); % potentially maximum discharge
                                                discharge(t-bi_all{n,m}(q,2)+1,1)=min(discharge(t-bi_all{n,m}(q,2)+1,1),max(upd_event_q{1,s}(t,bi_all{n,m}(q,1))-q_d(bi_all{n,m}(q,1)+(s-1)*n_qs,1)*X_rand{14}(n,m),0)); % accounts for limit discharge in river

                                            end

                                            if discharge(t-bi_all{n,m}(q,2)+1,1)>0 % water flows from river into hinterland -> estimate inundation volume and elevation in impact area
                                                wz_v(t-bi_all{n,m}(q,2)+1,1)=discharge(t-bi_all{n,m}(q,2)+1,1).*n_sec; % calculates inundation volume in impact area
                                                w_interp=zeros(length(iii),1); % interpolates inundation elevation in impact area
                                                for indi=1:length(iii)  % loop calculatesinundation elevation for all upstream failed segemnts in same impact zone based on volume at time step 1
                                                    w_interp(indi,1)=interp1(ve_rel_U{1,s}{1,iii(indi)}(:,2),ve_rel_U{1,s}{1,iii(indi)}(:,1),sum(wz_v), 'linear','extrap');
                                                end
                                                wz_h(t:end,bi_all{n,m}(q,1)+n_qs*(s-1))=repmat(min(w_interp),n_time-t+1,1); % lowest water level in impact zone is used
                                            end
                                        end
                                    end
                                end

                                [buf,~]=find(discharge,1,'last');
                                if buf==1 & wz_v_0==0 % checks that first discharge value does not exceed maximum discharge (relevant for very small impact zones)
                                    discharge(buf)=min(max(interp1(ve_rel_U{1,s}{1,iii(1)}(:,1),ve_rel_U{1,s}{1,iii(1)}(:,2),max(event_w{1,s}(:,bi_all{n,m}(q,1))), 'linear','extrap')-wz_v_0,0)/60^2,discharge(buf));
                                    wz_v(1,1)=wz_v_0+discharge(buf,1).*n_sec; % Calculates volume in hinterland
                                    wz_h(bi_all{n,m}(q,2):end,bi_all{n,m}(q,1)+n_qs*(s-1))=repmat(interp1(ve_rel_U{1,s}{1,iii(1)}(:,2),ve_rel_U{1,s}{1,iii(1)}(:,1),wz_v(1,1), 'linear','extrap'),n_time-t+1,1); % calculates inundation elevation in hinterland
                                end

                                %---- Actual ROUTING: the following part propagates the discharge reduction downstream
                                if max(discharge)>0 % checks if there is a discharge
                                    backup=200; % buffer needed to stabilie circshift()
                                    ende =n_t-bi_all{n,m}(q,2)+1; % length of discharge
                                    outflow=zeros(n_t-bi_all{n,m}(q,2)+1+backup,1); % outflow vector as discharge plus buffer
                                    outflow(1:ende,1)=discharge; % ermittelter discharge wird in outflow kopiert


                                    %--- generate outflow matrix (time steps x river segments)
                                    v_breach=vel_vec(1,bi_all{n,m}(q,1):n_qs)-vel_vec(1,bi_all{n,m}(q,1)); % translation vector
                                    qsp=bi_all{n,m}(q,1); % breach/overtopping segment
                                    Z=Z0(1:end-qsp+1)+Z1(qsp:end)-Z1(qsp); % attenuation vector
                                    [dT,q2,~]=unique(Z);
                                    q2=q2.';
                                    q2(1)=[];
                                    q2(end+1)=n_qs-qsp+1;
                                    dTmax=dT(end);
                                    om=[zeros(dTmax,1);outflow;zeros(dTmax,1)]; % makes sure that outflow is long enough for attenuation
                                    outflow_matrix=zeros(length(om),n_qs-qsp+1); % final discharge reduction matrix (time steps x river segments)
                                    q1=1;

                                    for i=1:length(q2) % for every unique attenuation value
                                        T=dT(i)*2+1; % number of time steps, in which outflow is distributed -> symmetric, [-dT, +dT]
                                        buffer=zeros(length(outflow)+2*dTmax,T); % temporary buffer, length = om, width=T
                                        for j=1:T % for loop, divides outflow (om) by T, replicates it T times (into columns of buffer) and shifts it differnetly much up and down in each column (each by j-dT(i))
                                            buffer(:,j)=bsxfun(@(M,delta)circshift(M,delta,1),om./T,j-dT(i)-1); % shift along temporal dimension
                                        end
                                        outflow_matrix(:,q1:q2(i))=repmat(sum(buffer,2),1,q2(i)-q1+1); % summation over all columns (differnet shifts)
                                        q1=q2(i)+1; % next attenuation value (new attenuation value T / dT)

                                    end
                                    [row,col]=find(cumsum(outflow_matrix)>0); % -> next lines make sure that discharge reductions dont happen earlier than the breach itself (due to strong attenuation)
                                    [~,ia,~]=unique(col);
                                    outflow_matrix=bsxfun(@(M,delta)circshift(M,delta,1),outflow_matrix,max(v_breach,(dTmax+1-row(ia)).')); % shift of discharges along temporal axis depending on translational vector
                                    outflow_matrix=outflow_matrix(dTmax+1:end,:); % cut it back to original length (without zeros)
                                    outflow_matrix(:,1)=0; % no updating at breach location

                                    outflow_matrix_s=zeros(size(outflow_matrix)); % discharge reduction, distributed to both river segments in a section
                                    for s=1:2
                                        ind=ceil((repmat(q_share(qsp+(s-1)*n_qs:n_qs+(s-1)*n_qs,1).',n_t-bi_all{n,m}(q,2)+1,1).*upd_event_q{1,1}(bi_all{n,m}(q,2):n_t,qsp:n_qs) + repmat(q_share(qsp+(s-1)*n_qs:n_qs+(s-1)*n_qs,2).',n_t-bi_all{n,m}(q,2)+1,1).*upd_event_q{1,2}(bi_all{n,m}(q,2):n_t,qsp:n_qs))./100);
                                        ind(ind==0)=1; % ind summes up discharges in all river reaches
                                        for ii=1:n_qs-qsp+1
                                            iii=ii+qsp-1;
                                            outflow_matrix_s(1:ende,ii)=outflow_matrix(1:ende,ii).*q_ant{iii+(s-1)*n_qs,1}(ind(:,ii),1); % depending on overall discharge in river section, discharge reduction is multiplied with a share for each segemnt (side)
                                        end
                                        upd_event_q{1,s}(bi_all{n,m}(q,2):n_t,bi_all{n,m}(q,1):n_qs)=max(upd_event_q{1,s}(bi_all{n,m}(q,2):n_t,bi_all{n,m}(q,1):n_qs)-outflow_matrix_s(1:ende,:),0); % update discharge downstream
                                        buf4=update_w_from_q(p_interp,s,upd_event_q{1,s},n_qs,ls_hs{s},X_rand{2}(n,m)); % update water level in river
                                        event_w{1,s}(bi_all{n,m}(q,2):n_t,bi_all{n,m}(q,1):n_qs)=buf4(bi_all{n,m}(q,2):n_t,bi_all{n,m}(q,1):n_qs); % update water level in river
                                    end
                                    ls_volumen_breach{1,bi_all{n,m}(q,3)}(bi_all{n,m}(q,2):n_t,bi_all{n,m}(q,1))=discharge.*n_sec; % inundation volume at segemnts
                                else
                                    clear_array=[clear_array q]; % Add segemnt if no discharge was calculated
                                end
                            end
                        end
                    end
                end
            elseif ~isempty(P) % if there is a detention basin activation
                for np=1:n_fp % iterate over every detention basin
                    [upd_event_q,A(n,P(np),m),t_fp]=p2_polder_akt(upd_event_q,event_w,q_ant,q_share,vel_vec,ueberreg,P,np,wv_rel,pb); % performs detention basin operation and updates discharge reduction downstream
                    if A(n,P(np),m)~=0 % detention basin was activated
                        for s=1:2
                            buf4=update_w_from_q(p_interp,s,upd_event_q{1,s},n_qs,ls_hs{s},X_rand{2}(n,m)); % update water level in river
                            event_w{1,s}(t_fp:duration(n),qs_fp(np):n_qs)=buf4(t_fp:duration(n),qs_fp(np):n_qs); % update water level in river
                        end
                    end
                end
            end

            if ~isempty(clear_array) % delete all non-breached and non-overtopped segemnts from list of failed segemnts bi
                bi_all{n,m}([clear_array],:) = [];
            end

            [buf,~]=find(bi_all{n,m}(:,4)==1);
            bi{n,m}=bi_all{n,m}(buf,:);

            for s=1:2
                ls_volumen_cum{1,n}{m,s}=sum(ls_volumen_breach{1,s},1); % Aggregate inundation volume per impact area
            end

            % Calculates (temporal) maximum water level in each river
            % section. Takes the lower (non equal zero) of the (maximum) water levels of the two river segments
            buf4=[max(event_w{1,1},[],1).',max(event_w{1,2},[],1).'];
            buf4(buf4==0)=1000;
            buf4=min(buf4,[],2);
            buf5=max([max(event_w{1,1},[],1).',max(event_w{1,2},[],1).'],[],2);
            w_max_all{n}(:,m)=buf4.*(q_share(1:n_qs,1).*q_share(1:n_qs,2))+buf5.*(1-(q_share(1:n_qs,1).*q_share(1:n_qs,2)));
        end
    end

    %---- Damage calculation:

    % Initializing variables
    z_volumen=cell(1,n_event); % cumulative volume in impact zone
    z_damage=cell(1,n_event); % cumulative damage in impact zone
    damage=zeros(n_sim,n_event); % overall damage in a MCS
    n_breach=zeros(n_sim,n_event); % number of breaches in a MCS
    n_innen=837; % number of river sections
    dam_innen=cell(n_event,1); % damage in river sections
    vd_rel_U=vd_rel; % volume- damage-water level relationship with sampled uncertainty

    for n=NN
        z_volumen{1,n}=zeros(n_sim,max(wzone));
        z_damage{1,n}=zeros(n_sim,max(wzone)+1);
        dam_innen{n}=zeros(size(w_max_all{n}));
        for m=1:n_sim
            for i=1:n_qs*2
                if ~isnan(vd_rel_U{1,i})
                    vd_rel_U{1,i}(:,3)=vd_rel{1,i}(:,3).*X_rand{10}(n,m); % Incorporate sampled uncertainty factors
                end
            end

            n_breach(m,n)=size(bi{n,m},1);
            z_volumen{1,n}(m,:)=(accumarray(wzone, [ls_volumen_cum{1,n}{m,1},ls_volumen_cum{1,n}{m,2}]))'; % Accumulate volume per impact zone
            for s=1:2
                iii=find(ls_volumen_cum{1,n}{m,s}).'; % find breach segemnts on one side
                if ~isempty(iii)
                    iii=[iii, wzone(iii+n_qs*(s-1))];
                    wz=unique(iii(:,2));
                    n_wz=length(wz);
                    for i=1:n_wz % iterates through all impact zones on that side with failed segemnts
                        ind_w=find(iii(:,2)==wz(i)); % identify segemnts that breached along this impact zone
                        if isscalar(ind_w) % only one segemnt along the zone failed
                            z_damage{1,n}(m,wz(i))=calc_damage(z_volumen{1,n}(m,wz(i)),iii(ind_w,1),vd_rel_U(1+n_qs*(s-1):n_qs+n_qs*(s-1))); % calculates damage through interpolation
                        else % multiple segments failed
                            buffer=calc_damage(repmat(z_volumen{1,n}(m,wz(i)),length(ind_w),1),iii(ind_w,1),vd_rel_U(1+n_qs*(s-1):n_qs+n_qs*(s-1))); % caculates damage with total volume using all vd relations of all affected segemnts
                            z_damage{1,n}(m,wz(i))=max(buffer); % assigns the highest damage as the decisive one
                        end
                    end
                end
            end
            for i=1:n_innen % calculates damage through interpolation for all river sections
                dam_innen{n}(i,m)=interp1(vd_rel_innen{i}(:,1),vd_rel_innen{i}(:,3)*X_rand{13}(n,m),w_max_all{n}(i,m),'linear', 'extrap');
            end
        end

        z_damage{1,n}(:,end)=sum(dam_innen{n},1).'; % adds one entry for cumulated (spatial) damage in all river sections
        damage(:,n)=sum(z_damage{1,n},2); % overall damage is sum of all impact zones plus river sections
    end
    
    % this section includes indirect damages, business interruption costs, costs to repair the dikes,
    % costs for flooding the detention basin 
    kd=800000;
    c_flutung=[0 0 0 0 0 0 0 0 0]; % Costs that incurr when basin is flooded. values are set to zero for confidential reasons
    mi=1.0533;
    A_FP=A;
    A_FP(A_FP>=1)=1;
    K_FP=A_FP.*repmat(c_flutung,n_event,1,n_sim); % costs for flooding the detention basin
    K_FP=squeeze(sum(K_FP,2)).';
    damage_all=damage.*X_rand{9}.'.*mi.*X_rand{12}.'+K_FP+n_breach.*kd; % overall damage

    % save outputs
    % ... flood damage, flood volume, number of dike breaches
end



