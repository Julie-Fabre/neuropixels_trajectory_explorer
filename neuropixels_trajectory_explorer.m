%% Neuropixels Trajector Explorer
% neuropixels_trajectory_explorer
% Andy Peters (peters.andrew.j@gmail.com)
%
% GUI for planning Neuropixels trajectories with the Allen CCF atlas
%
% Instructions for use:
% https://github.com/petersaj/neuropixels_trajectory_explorer

function neuropixels_trajectory_explorer

%% Checks and initialize
% Check MATLAB version
matlab_version = version('-date');
if str2num(matlab_version(end-3:end)) <= 2016
    error('Neuropixels Trajectory Explorer requires MATLAB 2016 or later');
end

% Check for dependencies
% (npy-matlab to load in atlas)
if ~exist('readNPY','file')
    error('"npy-matlab" code not found, download here and add to matlab path: https://github.com/kwikteam/npy-matlab')
end
if ~license('test','Statistics_Toolbox')
    error('MATLAB statistics toolbox required (https://uk.mathworks.com/products/statistics.html)')
end
if ~license('test','Image_Toolbox')
    error('MATLAB image processing toolbox required (https://uk.mathworks.com/products/image.html)')
end

% Initialize gui_data structure
gui_data = struct;

%% Load atlas and associated data

% Load in atlas
% Find path with CCF
if ~isdeployed
    % (if being run in matlab: find CCF in the matlab path)
    allen_atlas_path = fileparts(which('template_volume_10um.npy'));
    if isempty(allen_atlas_path)
        error('CCF atlas not in MATLAB path (click ''Set path'', add folder with CCF)');
    end
elseif isdeployed
    % (if being run standalone: use previous user-supplied path, or query if files not available)
    load('nte_paths.mat')
    allen_atlas_path = nte_paths.allen_atlas_path;

    if isempty(allen_atlas_path)
        % (use uigetdir_workaround: matlab-issued workaround for R2018a bug)
        allen_atlas_path = uigetdir_workaround([],'Select folder with Allen CCF');
    end

    ccf_present = false;
    while ~ccf_present
        tv_fn = [allen_atlas_path filesep 'template_volume_10um.npy'];
        av_fn = [allen_atlas_path filesep 'annotation_volume_10um_by_index.npy'];
        st_fn = [allen_atlas_path filesep 'structure_tree_safe_2017.csv'];

        tv_exist = exist(tv_fn,'file');
        av_exist = exist(av_fn,'file');
        st_exist = exist(st_fn,'file');

        ccf_files = {tv_fn,av_fn,st_fn};
        ccf_exist = [tv_exist,av_exist,st_exist];

        if any(~ccf_exist)
            % If CCF not present in specified directory, error out
            errordlg([{'Allen CCF files not found: '}, ...
                ccf_files(~ccf_exist)],'Allen CCF not found, select path again');
            allen_atlas_path = uigetdir_workaround([],'Allen CCF not found, select folder again:');
            if allen_atlas_path == 0
                return
            end
        else
            % If all CCF files present, save path for future
            nte_paths.allen_atlas_path = allen_atlas_path;
            nte_paths_fn = which('nte_paths.mat');
            save(nte_paths_fn,'nte_paths');
            ccf_present = true;
        end
    end
end

% Load CCF components
tv = readNPY([allen_atlas_path filesep 'template_volume_10um.npy']); % grey-scale "background signal intensity"
av = readNPY([allen_atlas_path filesep 'annotation_volume_10um_by_index.npy']); % the number at each pixel labels the area, see note below
st = load_structure_tree([allen_atlas_path filesep 'structure_tree_safe_2017.csv']); % a table of what all the labels mean

% Create CCF colormap
ccf_cmap = cell2mat(cellfun(@(x) hex2dec(mat2cell(x,1,[2,2,2]))'./255,st.color_hex_triplet,'uni',false));

%% Make transform matrix from CCF to bregma/mm coordinates
% (default: MRI-based transform, selectable in "Brain scaling > Atlas")
atlas_transform = 'MRI';
[ccf_bregma_tform,bregma_lambda_distance_avg,atlas_warp] = make_ccf_bregma_tform(atlas_transform);

%% Make GUI axes and objects

% Set up the gui
screen_size_px = get(0,'screensize');
gui_aspect_ratio = 1.7; % width/length
gui_width_fraction = 0.6; % fraction of screen width to occupy
gui_width_px = screen_size_px(3).*gui_width_fraction;
gui_position = [...
    (screen_size_px(3)-gui_width_px)/2, ... % left x
    (screen_size_px(4)-gui_width_px/gui_aspect_ratio)/2, ... % bottom y
    gui_width_px,gui_width_px/gui_aspect_ratio]; % width, height

probe_atlas_gui = figure('Toolbar','none','Menubar','none','color','w', ...
    'Name','Neuropixels Trajectory Explorer', ...
    'Units','pixels','Position',gui_position, ...
    'CloseRequestFcn',{@gui_close});

% Set up the atlas axes
axes_atlas = axes('Position',[-0.08,0.05,1,0.9],'ZDir','reverse');
axis(axes_atlas,'vis3d','equal','off','manual'); hold(axes_atlas,'on');

view([30,150]);
caxis([0 300]);
xlim([-5,5]);ylim([-8,6]);zlim([-1,6.5]);
grid_spacing = 0.5;
set(gca,'XTick',floor(min(xlim)):grid_spacing:ceil(max(xlim)));
set(gca,'YTick',floor(min(ylim)):grid_spacing:ceil(max(ylim)));
set(gca,'ZTick',floor(min(zlim)):grid_spacing:ceil(max(zlim)));
grid on;

% Set up the text to display coordinates
gui_position_px = getpixelposition(probe_atlas_gui);
probe_coordinates_text = annotation('textbox','String','No probe selected', ...
    'Units','normalized','Position',[0,0,1,1],'VerticalAlignment','top', ...
    'FontSize',12,'FontName','Consolas','PickableParts','none');

% Set up the probe area axes
axes_probe_areas = axes('Position',[0.80,0.01,0.15,0.95],'TickDir','in');
axes_probe_areas.ActivePositionProperty = 'position';
probe_areas_plot = image(axes_probe_areas,[0,1],0,0);
axes_probe_areas_probelimits = ...
    rectangle(axes_probe_areas, ...
    'position',[min(xlim(axes_probe_areas)),0,0,0], ...
    'edgecolor','b','linewidth',5);

set(axes_probe_areas,'FontSize',12);
set(axes_probe_areas,'XTick','','YColor','k','YDir','reverse');
ylabel(axes_probe_areas,'Depth (mm)');
axes_probe_areas.YAxisLocation = 'right';
title(axes_probe_areas,'Probe areas');


%% Create menu/buttons

probe_controls_menu = uimenu(probe_atlas_gui,'Text','Probe controls');
uimenu(probe_controls_menu,'Text','Display controls','MenuSelectedFcn',{@popup_controls,probe_atlas_gui});
uimenu(probe_controls_menu,'Text','Add probe','MenuSelectedFcn',{@probe_add,probe_atlas_gui});
uimenu(probe_controls_menu,'Text','Remove selected probe','MenuSelectedFcn',{@probe_remove,probe_atlas_gui});
uimenu(probe_controls_menu,'Text','Set entry','MenuSelectedFcn',{@set_probe_entry,probe_atlas_gui});
uimenu(probe_controls_menu,'Text','Set endpoint','MenuSelectedFcn',{@set_probe_endpoint,probe_atlas_gui});

scaling_menu = uimenu(probe_atlas_gui,'Text','Brain scaling');
uimenu(scaling_menu,'Text','Set bregma-lambda distance','MenuSelectedFcn',{@set_bregma_lambda_distance,probe_atlas_gui});
atlas_menu = uimenu(scaling_menu,'Text','Atlas');
uimenu(atlas_menu,'Text','MRI (live brain)','MenuSelectedFcn',{@set_atlas_transform,probe_atlas_gui,'MRI'},'Checked','on');
uimenu(atlas_menu,'Text','Paxinos & Franklin (3rd ed)','MenuSelectedFcn',{@set_atlas_transform,probe_atlas_gui,'Paxinos'});

mesh_areas_menu = uimenu(probe_atlas_gui,'Text','3D areas');
uimenu(mesh_areas_menu,'Text','List areas','MenuSelectedFcn',{@add_area_list,probe_atlas_gui});
uimenu(mesh_areas_menu,'Text','Search areas','MenuSelectedFcn',{@add_area_search,probe_atlas_gui});
uimenu(mesh_areas_menu,'Text','Hierarchy areas','MenuSelectedFcn',{@add_area_hierarchy,probe_atlas_gui});
uimenu(mesh_areas_menu,'Text','Remove areas','MenuSelectedFcn',{@remove_area,probe_atlas_gui});

display_menu = uimenu(probe_atlas_gui,'Text','Display');
name_menu = uimenu(display_menu,'Text','Trajectory areas');
uimenu(name_menu,'Text','Probe position','MenuSelectedFcn',{@set_areas_probe,probe_atlas_gui},'Checked','on')
uimenu(name_menu,'Text','Full trajectory','MenuSelectedFcn',{@set_areas_trajectory,probe_atlas_gui},'Checked','off')
name_menu = uimenu(display_menu,'Text','Region names');
uimenu(name_menu,'Text','Acronym','MenuSelectedFcn',{@set_name_acronym,probe_atlas_gui},'Checked','on')
uimenu(name_menu,'Text','Full','MenuSelectedFcn',{@set_name_full,probe_atlas_gui})
slice_menu = uimenu(display_menu,'Text','Slice');
uimenu(slice_menu,'Text','Anatomical','MenuSelectedFcn',{@visibility_tv_slice,probe_atlas_gui},'Checked','off')
uimenu(slice_menu,'Text','Annotated','MenuSelectedFcn',{@visibility_av_slice,probe_atlas_gui})
object_menu = uimenu(display_menu,'Text','Objects');
uimenu(object_menu,'Text','Brain outline','MenuSelectedFcn',{@visibility_brain_outline,probe_atlas_gui},'Checked','on');
uimenu(object_menu,'Text','Grid','MenuSelectedFcn',{@visibility_grid,probe_atlas_gui});
uimenu(object_menu,'Text','Probe','MenuSelectedFcn',{@visibility_probe,probe_atlas_gui},'Checked','on');
uimenu(object_menu,'Text','3D areas','MenuSelectedFcn',{@visibility_3d_areas,probe_atlas_gui},'Checked','on');
uimenu(object_menu,'Text','Dark mode','MenuSelectedFcn',{@visibility_darkmode,probe_atlas_gui});

connect_menu = uimenu(probe_atlas_gui,'Text','Connect');
manipulator_menu = uimenu(connect_menu,'Text','Manipulator');
uimenu(manipulator_menu,'Text','New Scale MPM','MenuSelectedFcn',{@connect_newscale,probe_atlas_gui});
uimenu(manipulator_menu,'Text','Scientifica Patchstar','MenuSelectedFcn',{@connect_scientifica,probe_atlas_gui});
record_menu = uimenu(connect_menu,'Text','Recording');
uimenu(record_menu,'Text','OpenEphys','MenuSelectedFcn',{@connect_openephys,probe_atlas_gui});
uimenu(record_menu,'Text','SpikeGLX','MenuSelectedFcn',{@connect_spikeglx,probe_atlas_gui});
uimenu(record_menu,'Text','Set recording slot','MenuSelectedFcn',{@set_probe_recording_slot,probe_atlas_gui});

saveload_menu = uimenu(probe_atlas_gui,'Text','Save/Load');
uimenu(saveload_menu,'Text','Save positions','MenuSelectedFcn',{@save_probe_positions,probe_atlas_gui});
uimenu(saveload_menu,'Text','Load positions','MenuSelectedFcn',{@load_probe_positions,probe_atlas_gui});


%%% Buttons
button_fontsize = 12;

% View angle buttons
button_position = [0,0,0.1,0.05];
view_button_h(1) = uicontrol('Parent',probe_atlas_gui,'Style','pushbutton','FontSize',button_fontsize, ...
    'Units','normalized','Position',button_position,'String','Coronal','Callback',{@view_coronal,probe_atlas_gui});
view_button_h(end+1) = uicontrol('Parent',probe_atlas_gui,'Style','pushbutton','FontSize',button_fontsize, ...
    'Units','normalized','Position',button_position,'String','Sagittal','Callback',{@view_sagittal,probe_atlas_gui});
view_button_h(end+1) = uicontrol('Parent',probe_atlas_gui,'Style','pushbutton','FontSize',button_fontsize, ...
    'Units','normalized','Position',button_position,'String','Horizontal','Callback',{@view_horizontal,probe_atlas_gui});
align(view_button_h,'fixed',0.1,'middle');

%% Create TCP server
% (currently used only to listen for external save command)

% Port = 27683 (APNTE on keypad)
connection_tcpserver = tcpserver("0.0.0.0",27683);
configureCallback(connection_tcpserver,"terminator", ...
    @(src,event,x) read_incoming(src,event,probe_atlas_gui));


%% Store initial GUI data
gui_data.tv = tv; % Intensity atlas
gui_data.av = av; % Annotated atlas
gui_data.st = st; % Labels table
gui_data.bregma_lambda_distance_avg = bregma_lambda_distance_avg; % Average bregma-lambda distance
gui_data.bregma_lambda_distance_curr = bregma_lambda_distance_avg; % Set current as average
gui_data.atlas_transform = atlas_transform; % Name of CCF-bregma transform
gui_data.cmap = ccf_cmap; % Atlas colormap
gui_data.ccf_bregma_tform_ref = ccf_bregma_tform; % Reference CCF-bregma transform
gui_data.ccf_bregma_tform = ccf_bregma_tform; % CCF-bregma transform to use (affine part, with mouse scaling)
gui_data.atlas_warp = atlas_warp; % Smooth non-affine corrections ([] if none)
gui_data.mouse_scale = 1; % Isotropic scaling from bregma-lambda distance
gui_data.structure_plot_idx = []; % Plotted structures

% Store handles
gui_data.handles.structure_patch = []; % Plotted structures
gui_data.handles.axes_atlas = axes_atlas; % Axes with 3D atlas
gui_data.handles.axes_probe_areas = axes_probe_areas; % Axes with probe areas
gui_data.handles.axes_probe_areas_probelimits = axes_probe_areas_probelimits; % Probe location on area plot
gui_data.handles.probe_areas_plot = probe_areas_plot; % Color-coded probe regions
gui_data.handles.slice_plot = surface(axes_atlas,'EdgeColor','none','Visible','off'); % Slice on 3D atlas
gui_data.handles.slice_volume = 'tv'; % The volume shown in the slice
gui_data.probe_coordinates_text = probe_coordinates_text; % Probe coordinates text
gui_data.handles.connection_tcpserver = connection_tcpserver; % TCP server

% Make 3D rotation the default state
h = rotate3d(axes_atlas);
h.Enable = 'on';
h.ButtonDownFilter = @rotate_clickable; % enable click-to-select during rotation
% Update the slice whenever a rotation is completed
h.ActionPostCallback = @update_slice;

% Set functions for key presses
hManager = uigetmodemanager(probe_atlas_gui);
[hManager.WindowListenerHandles.Enabled] = deal(false);
set(probe_atlas_gui,'KeyPressFcn',@key_press);
set(probe_atlas_gui,'KeyReleaseFcn',@key_release);

% Upload gui_data
guidata(probe_atlas_gui, gui_data);

% Draw brain outline
draw_brain(probe_atlas_gui);

end

function gui_close(probe_atlas_gui,eventdata)
% When closing gui, make sure all timers are ended

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Find all timers derived by the gui
if ~isdeployed
    % (only necessary if running from matlab)
    curr_timers = timerfindall;
    if ~isempty(curr_timers)
        gui_timers_idx = cellfun(@(x) x{2} == probe_atlas_gui,{curr_timers(:).TimerFcn});
        stop(curr_timers(gui_timers_idx));
        delete(curr_timers(gui_timers_idx));
    end
end

% Close the gui
delete(probe_atlas_gui);

end

%% Probe controls and slice/brain updating

function key_press(probe_atlas_gui,eventdata)

% Get guidata
gui_data = guidata(probe_atlas_gui);

% If no probes are selected, do nothing
if ~isfield(gui_data,'selected_probe') || isempty(gui_data.selected_probe)
    return
end

% Step sizes
step_size_position = 0.1; % position, mm
step_size_rotation = 10; % angle, deg

% Update probe coordinates
ap_offset = 0;
ml_offset = 0;
angle_ap_offset = 0;
angle_ml_offset = 0;

update_probe_flag = false;

switch eventdata.Key
    case 'uparrow'
        if isempty(eventdata.Modifier)
            ap_offset = step_size_position;
        elseif any(strcmp(eventdata.Modifier,'shift'))
            angle_ap_offset = step_size_position;
        elseif any(strcmp(eventdata.Modifier,'alt'))
            gui_data.probe(gui_data.selected_probe).dv = ...
                gui_data.probe(gui_data.selected_probe).dv - step_size_position;
            update_probe_flag = true;
            guidata(probe_atlas_gui,gui_data);
        end
    case 'downarrow'
        if isempty(eventdata.Modifier)
            ap_offset = -step_size_position;
        elseif any(strcmp(eventdata.Modifier,'shift'))
            angle_ap_offset = -step_size_position;
        elseif any(strcmp(eventdata.Modifier,'alt'))
            gui_data.probe(gui_data.selected_probe).dv = ...
                gui_data.probe(gui_data.selected_probe).dv + step_size_position;
            update_probe_flag = true;
            guidata(probe_atlas_gui,gui_data);
        end
    case 'leftarrow'
        if isempty(eventdata.Modifier)
            ml_offset = -step_size_position;
        elseif any(strcmp(eventdata.Modifier,'shift'))
            angle_ml_offset = -step_size_position;
        elseif any(strcmp(eventdata.Modifier,'control'))
            gui_data.probe(gui_data.selected_probe).angle = ...
                mod(gui_data.probe(gui_data.selected_probe).angle + ...
                [0;0;-step_size_rotation],360);
            update_probe_flag = true;
        end
    case 'rightarrow'
        if isempty(eventdata.Modifier)
            ml_offset = step_size_position;
        elseif any(strcmp(eventdata.Modifier,'shift'))
            angle_ml_offset = step_size_position;
        elseif any(strcmp(eventdata.Modifier,'control'))
            gui_data.probe(gui_data.selected_probe).angle = ...
                mod(gui_data.probe(gui_data.selected_probe).angle + ...
                [0;0;+step_size_rotation],360);
            update_probe_flag = true;
        end
end

% Draw updated trajectory
old_trajectory_vector = get(gui_data.probe(gui_data.selected_probe).trajectory,{'XData','YData'});

set(gui_data.probe(gui_data.selected_probe).trajectory,'XData', ...
    old_trajectory_vector{1} + repmat(ml_offset,1,2) + [0,angle_ml_offset]);
set(gui_data.probe(gui_data.selected_probe).trajectory,'YData', ...
    old_trajectory_vector{2} + repmat(ap_offset,1,2) + [0,angle_ap_offset]);

% Update position (only if insertion point doesn't change)
if update_probe_flag
    update_probe_position(probe_atlas_gui);
end

% Upload gui_data
guidata(probe_atlas_gui, gui_data);

end

function key_release(probe_atlas_gui,eventdata)

% Get guidata
gui_data = guidata(probe_atlas_gui);

% If no probes are selected, do nothing
if ~isfield(gui_data,'selected_probe') || isempty(gui_data.selected_probe)
    return
end

% On any key release: update the probe coordinates/position and slice
update_probe_position(probe_atlas_gui);
update_probe_areas_coordinates(probe_atlas_gui);
update_slice(probe_atlas_gui);

end


function update_slice(probe_atlas_gui,varargin)

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Only update the slice if it's visible and a probe is selected
if strcmp(gui_data.handles.slice_plot(1).Visible,'on') && ...
        isfield(gui_data,'selected_probe') && ...
        ~isempty(gui_data.selected_probe)

    % Get trajectory and probe location
    trajectory_position = cell2mat(get( ...
        gui_data.probe(gui_data.selected_probe).trajectory, ...
        {'XData','YData','ZData'})')';

    probe_position = permute(cell2mat(permute(get( ...
        gui_data.probe(gui_data.selected_probe).line, ...
        {'XData','YData','ZData'}),[1,3,2])),[2,3,1]);

    if size(probe_position,3) > 1
        % If multiple shanks: use vector across shank points
        plot_vector = diff(permute(probe_position(1,:,[1,end]),[3,2,1]));
    else
        % Otherwise: use plane perpendicular to camera viewpoint

        % Get current position of camera
        curr_campos = campos(gui_data.handles.axes_atlas);

        % Get trajectory-camera vector
        trajectory_camera_vector = trajectory_position(1,:) - curr_campos;

        % Get the vector to plot the plane in (along with probe vector)
        plot_vector = cross(trajectory_camera_vector,diff(trajectory_position,[],1));
    end

    % Get the normal vector of the plane
    normal_vector = cross(plot_vector,diff(trajectory_position));

    % Get the plane offset through the probe
    plane_offset = -(normal_vector*trajectory_position(1,:)');

    % Define a plane of points to index
    % (the plane grid is defined based on the which cardinal plan is most
    % orthogonal to the plotted plane. this is janky but it works)
    ml_lim = xlim(gui_data.handles.axes_atlas);
    ap_lim = ylim(gui_data.handles.axes_atlas);
    dv_lim = zlim(gui_data.handles.axes_atlas);

    slice_px_space = 0.03; % resolution of slice to grab
    [~,cam_plane] = max(abs(normal_vector./norm(normal_vector)));
    switch cam_plane
        case 1
            [plane_ap_bregma,plane_dv_bregma] = ndgrid(...
                ap_lim(1):slice_px_space:ap_lim(2),...
                dv_lim(1):slice_px_space:dv_lim(2));
            plane_ml_bregma = ...
                (normal_vector(2)*plane_ap_bregma+normal_vector(3)*plane_dv_bregma + plane_offset)/ ...
                -normal_vector(1);

        case 2
            [plane_ml_bregma,plane_dv_bregma] = ndgrid(...
                ml_lim(1):slice_px_space:ml_lim(2),...
                dv_lim(1):slice_px_space:dv_lim(2));
            plane_ap_bregma = ...
                (normal_vector(3)*plane_dv_bregma+normal_vector(1)*plane_ml_bregma + plane_offset)/ ...
                -normal_vector(2);

        case 3
            [plane_ml_bregma,plane_ap_bregma] = ndgrid(...
                ml_lim(1):slice_px_space:ml_lim(2),...
                ap_lim(1):slice_px_space:ap_lim(2));
            plane_dv_bregma = ...
                (normal_vector(2)*plane_ap_bregma+normal_vector(1)*plane_ml_bregma + plane_offset)/ ...
                -normal_vector(3);
    end

    % Transform bregma coordinates to CCF coordinates
    [plane_ml_ccf,plane_ap_ccf,plane_dv_ccf] = ...
        bregma2ccf(gui_data,plane_ml_bregma,plane_ap_bregma,plane_dv_bregma);

    % Grab pixels from (selected) volume
    plane_coords = ...
        round([plane_ap_ccf(:),plane_dv_ccf(:),plane_ml_ccf(:)]);
    plane_coords_inbounds = all(plane_coords > 0 & ...
        plane_coords <= size(gui_data.tv),2);

    plane_idx = sub2ind(size(gui_data.tv), ...
        plane_coords(plane_coords_inbounds,1), ...
        plane_coords(plane_coords_inbounds,2), ...
        plane_coords(plane_coords_inbounds,3));

    switch gui_data.handles.slice_volume
        case 'tv'
            curr_slice = nan(size(plane_ap_ccf));
            curr_slice(plane_coords_inbounds) = gui_data.tv(plane_idx);
            curr_slice(curr_slice < 20) = NaN; % threshold values

            colormap(gui_data.handles.axes_atlas,'gray');
            caxis(gui_data.handles.axes_atlas,[0,255]);

        case 'av'
            curr_slice = nan(size(plane_ap_ccf));
            curr_slice(plane_coords_inbounds) = gui_data.av(plane_idx);
            curr_slice(curr_slice <= 1) = NaN; % threshold values

            curr_slice(boundarymask(max(curr_slice,0),4)) = 0;

            colormap(gui_data.handles.axes_atlas,gui_data.cmap);
            caxis(gui_data.handles.axes_atlas,[1,size(gui_data.cmap,1)]);
    end

    % Update the slice display
    set(gui_data.handles.slice_plot, ...
        'XData',plane_ml_bregma,'YData',plane_ap_bregma,'ZData',plane_dv_bregma,'CData',curr_slice);

end

end


function set_probe_entry(h,eventdata,probe_atlas_gui)

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Prompt for angles
prompt_text = { ...
    'AP position (mm from bregma)', ...
    'ML position (mm from bregma)', ...
    'Azimuth angle (relative to lambda -> bregma)', ....
    'Elevation angle (relative to horizontal)', ...
    'Rotation angle'};

new_probe_position_input = inputdlg(prompt_text,'Set probe position',1);
if any(cellfun(@isempty,new_probe_position_input))
    error('Not all coordinates entered');
end
new_probe_position = cellfun(@str2num,new_probe_position_input);

% Convert degrees to radians
probe_angle = new_probe_position(3:5);

% Update the probe and trajectory reference
ml_lim = xlim(gui_data.handles.axes_atlas);
ap_lim = ylim(gui_data.handles.axes_atlas);
dv_lim = zlim(gui_data.handles.axes_atlas);
max_ref_length = norm([range(ap_lim);range(dv_lim);range(ml_lim)]);
[x,y,z] = sph2cart( ...
    deg2rad(90-probe_angle(1)),  ...
    deg2rad(180+probe_angle(2)), ...
    -max_ref_length);

% Get top of probe reference with user brain intersection point
% (get DV location of brain surface at chosen ML/AP point)
dv_query_bregma = interp1([0,1], ...
    [new_probe_position([2,1])',-1; ...
    new_probe_position([2,1])',6],linspace(0,1,100));
[ml_query_ccf,ap_query_ccf,dv_query_ccf] = ...
    bregma2ccf(gui_data, ...
    dv_query_bregma(:,1),dv_query_bregma(:,2),dv_query_bregma(:,3));

atlas_downsample = 5;
dv_ccf_line = interpn( ...
    imresize3(gui_data.av,1/atlas_downsample,'nearest'), ...
    ap_query_ccf/atlas_downsample, ...
    dv_query_ccf/atlas_downsample, ...
    ml_query_ccf/atlas_downsample,'nearest');
dv_brain_intersect_idx = find(dv_ccf_line > 1,1);

probe_brain_dv = dv_query_bregma(dv_brain_intersect_idx,3);

% (back up to 0 DV in CCF space)
probe_ref_top_ap = interp1(probe_brain_dv+[0,z],new_probe_position(1)+[0,y],0,'linear','extrap');
probe_ref_top_ml = interp1(probe_brain_dv+[0,z],new_probe_position(2)+[0,x],0,'linear','extrap');

% Set new probe position
probe_ref_top = [probe_ref_top_ml,probe_ref_top_ap,0];
probe_ref_bottom = probe_ref_top + [x,y,z];
trajectory_vector = [probe_ref_top;probe_ref_bottom]';

set(gui_data.probe(gui_data.selected_probe).trajectory, ...
    'XData',trajectory_vector(1,:), ...
    'YData',trajectory_vector(2,:), ...
    'ZData',trajectory_vector(3,:));

% Upload gui_data
gui_data.probe(gui_data.selected_probe).angle = probe_angle;
guidata(probe_atlas_gui, gui_data);

% Update probe and slice
update_probe_position(probe_atlas_gui);
update_probe_areas_coordinates(probe_atlas_gui);
update_slice(probe_atlas_gui);

end

function set_probe_endpoint(h,eventdata,probe_atlas_gui)

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Prompt for angles
prompt_text = { ...
    'AP position (mm from bregma)', ...
    'ML position (mm from bregma)', ...
    'DV position (mm from bregma)', ...
    'Azimuth angle (relative to lambda -> bregma)', ....
    'Elevation angle (relative to horizontal)', ...
    'Rotation angle'};

new_probe_position_input = inputdlg(prompt_text,'Set probe position',1);
if any(cellfun(@isempty,new_probe_position_input))
    error('Not all coordinates entered');
end
new_probe_position = cellfun(@str2num,new_probe_position_input);

probe_angle = new_probe_position(4:6);

% Convert degrees to radians
probe_angle_rad = deg2rad(probe_angle(1:2));

% Update the probe and trajectory reference
ml_lim = xlim(gui_data.handles.axes_atlas);
ap_lim = ylim(gui_data.handles.axes_atlas);
dv_lim = zlim(gui_data.handles.axes_atlas);
max_ref_length = norm([range(ap_lim);range(dv_lim);range(ml_lim)]);
[y,x,z] = sph2cart(pi+probe_angle_rad(1),pi-probe_angle_rad(2),max_ref_length);

% Move probe reference (draw line through point and DV 0 with max length)
probe_ref_top_ap = interp1(new_probe_position(3)+[0,z],new_probe_position(1)+[0,y],0,'linear','extrap');
probe_ref_top_ml = interp1(new_probe_position(3)+[0,z],new_probe_position(2)+[0,x],0,'linear','extrap');

probe_ref_top = [probe_ref_top_ml,probe_ref_top_ap,0];
probe_ref_bottom = probe_ref_top + [x,y,z];
trajectory_vector = [probe_ref_top;probe_ref_bottom]';

set(gui_data.probe(gui_data.selected_probe).trajectory, ...
    'XData',trajectory_vector(1,:), ...
    'YData',trajectory_vector(2,:), ...
    'ZData',trajectory_vector(3,:));

% Upload gui_data
gui_data.probe(gui_data.selected_probe).angle = probe_angle;
guidata(probe_atlas_gui, gui_data);

% Update probe and slice
update_probe_position(probe_atlas_gui);
update_probe_areas_coordinates(probe_atlas_gui);
update_slice(probe_atlas_gui);

end


function gui_data = update_probe_position(probe_atlas_gui)
% Update the probe position position relative to trajectory vector angles,
% stored rotation angle, and stored DV position

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Get the trajectory angle
trajectory_vector = cell2mat( ...
    get(gui_data.probe(gui_data.selected_probe).trajectory, ...
    {'XData','YData','ZData'})');

[trajectory_azimuth_sph,trajectory_elevation_sph] = cart2sph( ...
    diff(trajectory_vector(1,:)), ...
    diff(trajectory_vector(2,:)), ...
    diff(trajectory_vector(3,:)));

% Get probe shank coordinates relative to rotation
probe_rotation_rad = -deg2rad(gui_data.probe(gui_data.selected_probe).angle(3));
probe_angle_rad = [probe_rotation_rad, ...
    pi/2-trajectory_elevation_sph, ...
    trajectory_azimuth_sph+pi/2];

% Create rotation transform matricies
R_shank = [cos(probe_angle_rad(1)) -sin(probe_angle_rad(1)) 0; sin(probe_angle_rad(1)) cos(probe_angle_rad(1)) 0; 0 0 1];
R_elevation = [1 0 0; 0 cos(probe_angle_rad(2)) -sin(probe_angle_rad(2)); 0 sin(probe_angle_rad(2)) cos(probe_angle_rad(2))];
R_azimuth = [cos(probe_angle_rad(3)) -sin(probe_angle_rad(3)) 0; sin(probe_angle_rad(3)) cos(probe_angle_rad(3)) 0; 0 0 1];
R_probe = R_azimuth*R_elevation*R_shank;

% Rotate and translate default shanks to follow trajectory
shank_translate = trajectory_vector(:,1); % (move to trajectory top)
shank_ref_vec = gui_data.probe(gui_data.selected_probe).reference_vector;
shank_ref_vec_flat = reshape(permute(shank_ref_vec,[3,1,2]),3,[]);
shank_vector_flat = R_probe*shank_ref_vec_flat + shank_translate;
shank_vector = permute(reshape(shank_vector_flat,3,2,[]),[2 3 1]);

% Get current probe (reference shank) DV position
ref_shank = gui_data.probe(gui_data.selected_probe).ref_shank;
dv_target = gui_data.probe(gui_data.selected_probe).dv;

dv_ref = shank_vector(:,ref_shank,3);
new_probe_position = reshape(interp1(dv_ref, ...
    reshape(shank_vector,2,[]), ...
    dv_target-[diff(dv_ref),0],'linear','extrap'),size(shank_vector));

% Update shank line positions
for curr_shank = 1:size(shank_vector,2)
    gui_data.probe(gui_data.selected_probe).line(curr_shank).XData = new_probe_position(:,curr_shank,1);
    gui_data.probe(gui_data.selected_probe).line(curr_shank).YData = new_probe_position(:,curr_shank,2);
    gui_data.probe(gui_data.selected_probe).line(curr_shank).ZData = new_probe_position(:,curr_shank,3);
end

% Update probe angles
gui_data.probe(gui_data.selected_probe).angle(1:2) = ...
    mod(rad2deg([-trajectory_azimuth_sph,trajectory_elevation_sph]) + ...
    [90,0],360);

% Upload gui_data
guidata(probe_atlas_gui, gui_data);

end

function update_probe_areas_coordinates(probe_atlas_gui,varargin)
% Update the areas and coordinates for the current probe position

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Get current probe location
probe_vector = permute(cell2mat(permute(get( ...
    gui_data.probe(gui_data.selected_probe).line, ...
    {'XData','YData','ZData'}),[1,3,2])),[2,3,1]);

n_shanks = size(probe_vector,3);

% Interpolate to extremes of probe range
ml_lim = xlim(gui_data.handles.axes_atlas);
ap_lim = ylim(gui_data.handles.axes_atlas);
dv_lim = zlim(gui_data.handles.axes_atlas);
max_ref_length = norm([range(ap_lim);range(dv_lim);range(ml_lim)]);

sample_points = (-max_ref_length:0.001:max_ref_length)';
probe_sample_points_bregma = reshape( ...
    interp1([0,gui_data.probe(gui_data.selected_probe).length], ...
    reshape(probe_vector,2,[]), ...
    sample_points,'linear','extrap'), ...
    [length(sample_points),size(probe_vector,[2,3])]);

probe_sample_points_ccf_flat = ...
    round(bregma2ccf(gui_data, ...
    reshape(permute(probe_sample_points_bregma,[1,3,2]),[],3)));

inbounds_idx = all(probe_sample_points_ccf_flat > 0 & ...
    probe_sample_points_ccf_flat <= size(gui_data.av,[3,1,2]),2);

probe_sample_ccf_idx = ...
    sub2ind(size(gui_data.av), ...
    probe_sample_points_ccf_flat(inbounds_idx,2), ...
    probe_sample_points_ccf_flat(inbounds_idx,3), ...
    probe_sample_points_ccf_flat(inbounds_idx,1));

probe_areas = ones(length(sample_points),n_shanks);
probe_areas(inbounds_idx) = gui_data.av(probe_sample_ccf_idx);

% Only plot areas that have index >1 (in-brain)
plot_probe_areas_idx = find(any(probe_areas > 1,2));
probe_areas_plot = probe_areas(plot_probe_areas_idx,:);

% Get insertion coordinate
ref_shank = gui_data.probe(gui_data.selected_probe).ref_shank;
insertion_point = probe_sample_points_bregma( ...
    plot_probe_areas_idx(find(probe_areas_plot(:,ref_shank) > 1,1,'first')),:,ref_shank);

if isempty(insertion_point)
    % (don't update if there isn't an insertion point)
    set(gui_data.probe_coordinates_text,'String','Probe trajectory is outside brain');
    return
end

% Get current depth of probe relative to insertion coordinate
probe_depth = pdist2(insertion_point,probe_vector(2,:,ref_shank)).* ...
    sign(probe_vector(2,3,ref_shank) - insertion_point(3));

% Get area depths relative to insertion coordinate
probe_areas_plot_depth = pdist2(insertion_point, ...
    probe_sample_points_bregma(plot_probe_areas_idx,:,ref_shank))';

% Get colors for all areas (draw white lines between areas)
probe_areas_hexcolors = gui_data.st.color_hex_triplet(probe_areas_plot);
probe_areas_rgbcolors = cell2mat(cellfun(@(x) ...
    permute(hex2dec({x(1:2),x(3:4),x(5:6)})'./255,[1,3,2]), ...
    probe_areas_hexcolors,'uni',false));
for curr_shank = 1:n_shanks
    probe_areas_rgbcolors(imdilate(boundarymask( ...
        probe_areas_plot(:,curr_shank)),ones(20,1)),curr_shank,:) = 1;
end

% Get boundaries, centers, and labels for all areas
if ~isfield(gui_data,'display_region_name')
    gui_data.display_region_name = 'acronym';
end

probe_area_boundaries = cell(n_shanks,1);
probe_area_centers = cell(n_shanks,1);
probe_area_labels = cell(n_shanks,1);
probe_area_hexcolors = cell(n_shanks,1);
for curr_shank = 1:n_shanks

    shank_areas_plot = probe_areas_plot(:,curr_shank);
    shank_areas_boundaries_idx = intersect(unique( ...
        [find(shank_areas_plot ~= 1,1,'first'); ...
        find(diff(shank_areas_plot) ~= 0); ...
        find(shank_areas_plot ~= 1,1,'last')]), ...
        find(shank_areas_plot ~= 1));
    shank_areas_centers_idx = round(shank_areas_boundaries_idx(1:end-1) + ...
        diff(shank_areas_boundaries_idx)/2);

    probe_area_boundaries{curr_shank} = ...
        probe_areas_plot_depth(shank_areas_boundaries_idx);
    probe_area_centers{curr_shank} = ...
        probe_areas_plot_depth(shank_areas_centers_idx);
    probe_area_labels{curr_shank} = ...
        gui_data.st.(gui_data.display_region_name)(probe_areas_plot(shank_areas_centers_idx,curr_shank));
    probe_area_hexcolors{curr_shank} = ...
        probe_areas_hexcolors(shank_areas_centers_idx);
end

% Update area plot and labels
set(gui_data.handles.axes_probe_areas, ...
    'YTick',floor(probe_areas_plot_depth(1)):0.5: ...
    ceil(probe_areas_plot_depth(end)));
set(gui_data.handles.probe_areas_plot, ...
    'XData',1:n_shanks, ...
    'YData',probe_areas_plot_depth, ...
    'CData',probe_areas_rgbcolors);

probe_area_shank = cellfun(@(x,shank) ones(length(x),1).*shank, ...
    probe_area_centers,num2cell(1:n_shanks)','uni',false);

delete(findobj(gui_data.handles.axes_probe_areas,'Type','text'));
text_h = text(gui_data.handles.axes_probe_areas, ...
    vertcat(probe_area_shank{:}), ...
    vertcat(probe_area_centers{:}),vertcat(probe_area_labels{:}), ...
    'FontSize',12,'HorizontalAlignment','center','clipping','on');
switch gui_data.display_region_name
    case 'acronym'
        set(text_h,'clipping','on')
    case 'safe_name'
        set(text_h,'clipping','off')
end

% Update probe insertion point
[gui_data.probe(gui_data.selected_probe).insertion_point.XData, ...
    gui_data.probe(gui_data.selected_probe).insertion_point.YData, ...
    gui_data.probe(gui_data.selected_probe).insertion_point.ZData] = ...
    deal(insertion_point(1),insertion_point(2),insertion_point(3));

% Update area plot (user-selected zoom as probe or full trajectory)
probe_depth_limits = probe_depth - ...
    [gui_data.probe(gui_data.selected_probe).length,0];

gui_data.handles.axes_probe_areas_probelimits.Position = ...
    [0.5,probe_depth_limits(1),n_shanks,diff(probe_depth_limits)];

if ~isfield(gui_data,'display_areas')
    gui_data.display_areas = 'probe';
end
axis(gui_data.handles.axes_probe_areas,'tight');
switch gui_data.display_areas
    case 'probe'
        % Set limits to probe, turn off probe box
        ylim(gui_data.handles.axes_probe_areas,probe_depth_limits)
        gui_data.handles.axes_probe_areas_probelimits.Visible = 'off';
        title(gui_data.handles.axes_probe_areas,'Probe areas');
    case 'trajectory'
        % Set limits to whole trajectory, turn off probe box
        ylim(gui_data.handles.axes_probe_areas,prctile(probe_areas_plot_depth,[0,100]));
        gui_data.handles.axes_probe_areas_probelimits.Visible = 'on';
        title(gui_data.handles.axes_probe_areas,'Trajectory areas');
end

% Update the text
% (manipulator angles)
probe_angle_text = sprintf('Angle:      %.0f%c azimuth, %.0f%cH/%.0f%cV elevation, %.0f%c rotation', ...
    gui_data.probe(gui_data.selected_probe).angle(1),char(176), ...
    gui_data.probe(gui_data.selected_probe).angle(2),char(176), ...
    90-gui_data.probe(gui_data.selected_probe).angle(2),char(176), ...
    gui_data.probe(gui_data.selected_probe).angle(3),char(176));
% (probe insertion point and depth)
probe_insertion_text = sprintf('Insertion: % .2f AP, % .2f ML, % .2f DV', ...
    insertion_point(2),insertion_point(1),insertion_point(3));
% (probe tip)
probe_tip_text = sprintf('Tip:       % .2f AP, % .2f ML, % .2f DV, % .2f depth (Z)', ...
    probe_vector(2,[2,1,3],ref_shank),probe_depth);
% (bregma-lambda distance for scaling)
bregma_lambda_text = sprintf('Bregma-Lambda distance: % .2f mm (%s atlas)', ...
    gui_data.bregma_lambda_distance_curr,gui_data.atlas_transform);
% (connection status)
manipulator_text = [];
recording_text = [];
if isfield(gui_data,'connection')
    if isfield(gui_data.connection,'manipulator')
        manipulator_text = sprintf('Connected manipulator: %s', ...
            gui_data.connection.manipulator.model);
    end
    if isfield(gui_data.connection,'recording')
        recording_text = sprintf('Connected recording: %s', ...
            gui_data.connection.recording.software);
    end
end

% (combine and update)
probe_text = {probe_angle_text,probe_insertion_text, ...
    probe_tip_text,bregma_lambda_text, ...
    manipulator_text,recording_text};
set(gui_data.probe_coordinates_text,'String',probe_text(cellfun(@(x) ~isempty(x),probe_text)));

% If recording software is connected, send areas for display
if isfield(gui_data,'connection') && ...
        isfield(gui_data.connection,'recording')
    send_recording_areas(gui_data, ...
        probe_depth, ...
        probe_area_boundaries, ...
        probe_area_labels, ...
        probe_area_hexcolors);
end

% Upload gui_data
guidata(probe_atlas_gui, gui_data);

end


function update_brain_scale(probe_atlas_gui,bregma_lambda_distance)
% Update the scaling of the brain based on the bregma-lambda distance

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Add "rescaling" message
set(gui_data.probe_coordinates_text,'String','RESCALING BRAIN...');
set(gui_data.probe_coordinates_text,'Color','r');
drawnow;

% Get the sizing scale of this mouse to the reference atlas
mouse_scale = bregma_lambda_distance/ ...
    gui_data.bregma_lambda_distance_avg;

% Apply scale to reference transform and set to new transform
mouse_scale_tform = eye(4).*[repmat(mouse_scale,3,1);1];
gui_data.ccf_bregma_tform.T = gui_data.ccf_bregma_tform_ref.T*mouse_scale_tform;
gui_data.mouse_scale = mouse_scale;

% Update current bregma-lambda distance
gui_data.bregma_lambda_distance_curr = bregma_lambda_distance;

% Upload gui_data
guidata(probe_atlas_gui, gui_data);

% Redraw to new scale:
% - Brain outline
draw_brain(probe_atlas_gui);
% - 3D areas
for redraw_area = gui_data.structure_plot_idx
    draw_areas(probe_atlas_gui,redraw_area)
end
% - Slice
update_slice(probe_atlas_gui);

% Update probe coordinates
update_probe_areas_coordinates(probe_atlas_gui);

% Restore text color
set(gui_data.probe_coordinates_text,'Color','k')

end


%% Control functions

function view_coronal(h,eventdata,probe_atlas_gui)
% Set coronal view
gui_data = guidata(probe_atlas_gui);
view(gui_data.handles.axes_atlas,[0,0]);
update_slice(probe_atlas_gui);
% (hacky - switch focus back to axes)
set(h,'enable','off');drawnow;set(h,'enable','on');
end

function view_sagittal(h,eventdata,probe_atlas_gui)
% Set sagittal view
gui_data = guidata(probe_atlas_gui);
view(gui_data.handles.axes_atlas,[-90,0]);
update_slice(probe_atlas_gui);
% (hacky - switch focus back to axes)
set(h,'enable','off');drawnow;set(h,'enable','on');
end

function view_horizontal(h,eventdata,probe_atlas_gui)
% Set horizontal view
gui_data = guidata(probe_atlas_gui);
view(gui_data.handles.axes_atlas,[0,90]);
update_slice(probe_atlas_gui);
% (hacky - switch focus back to axes)
set(h,'enable','off');drawnow;set(h,'enable','on');
end

function popup_controls(~,~,~)

CreateMode.Interpreter = 'tex';
CreateMode.WindowStyle = 'non-modal';

msgbox({'\fontsize{16}\bfProbe controls: ', ...
    '\fontsize{14}\rmWhole probe: Arrow keys', ...
    'Probe insertion depth: Alt + Arrow keys', ...
    'Probe rotation angle: Ctrl + Arrow keys', ...
    'Probe tip (changes angle): Shift + Arrow keys', ...
    'Select probe (if >1): Click probe, selected is \color{blue}blue'}, ...
    'Keyboard controls','help',CreateMode);

end

function probe_add(~,~,probe_atlas_gui,probe_type)
% Add probe

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Get index of new probe
if ~isfield(gui_data,'probe')
    % (first probe)
    new_probe_idx = 1;
else
    % (additional probes)
    new_probe_idx = length(gui_data.probe) + 1;
end

% Select probe type (if not input)
if nargin < 4 || isempty(probe_type)
    probe_types = {'Neuropixels 1.0','Neuropixels 2.0','Cambridge NeuroTech'};
    [probe_type_idx,probe_type_selected] = listdlg( ...
        'PromptString',sprintf('Probe %d: choose type',new_probe_idx), ...
        'ListString',probe_types, ...
        'SelectionMode','single');
    if ~probe_type_selected
        % If no probe selected, do nothing
        return
    else
        probe_type = probe_types{probe_type_idx};
    end
end

% Draw probe trajectory
trajectory_top = [0,0,-0.1];
trajectory_bottom = [0,0,6];
trajectory_vector = [trajectory_top',trajectory_bottom'];
trajectory_line = line(gui_data.handles.axes_atlas, ...
    trajectory_vector(1,:),trajectory_vector(2,:),trajectory_vector(3,:), ...
    'linewidth',1.5,'color','r','linestyle','--');

% Define default trajectory vector
probe_default_vector = [0,0,0;0,0,1]';

% Create probe shank geometry for selected type
switch probe_type
    case 'Neuropixels 1.0'
        probe_length = 3.840;
        shank_vector = permute(probe_default_vector.*probe_length,[3,2,1]);
    case 'Neuropixels 2.0'
        probe_length = 3.840;
        shank_x = (0:3)*0.25;
        shank_vector = permute(probe_default_vector.*probe_length + ...
            permute(padarray(shank_x,[2,0],0,'post'),[1,3,2]),[2,3,1]);
    case 'Cambridge NeuroTech'
        [json_file,json_path] = uigetfile('*.json','Select Cambridge NeuroTech JSON file...');
        probe_info = jsondecode(fileread(fullfile(json_path,json_file)));

        switch probe_info.probes.si_units
            case 'um'
                probe_scaling = 1000;
            case 'mm'
                probe_scaling = 1;
        end

        probe_length = range(probe_info.probes.contact_positions(:,2))/probe_scaling;

        [~,~,shank_id] = unique(probe_info.probes.shank_ids);
        shank_x = reshape(accumarray(shank_id, ...
            probe_info.probes.contact_positions(:,1), ...
            [max(shank_id),1],@mean),1,[])/probe_scaling;

        shank_vector = permute(probe_default_vector.*probe_length + ...
            permute(padarray(shank_x,[2,0],0,'post'),[1,3,2]),[2,3,1]);
end

% Draw probe
probe_line = line(gui_data.handles.axes_atlas, ...
    shank_vector(:,:,1), ...
    shank_vector(:,:,2), ...
    shank_vector(:,:,3), ...
    'color','m','linewidth',2);

% Draw probe insertion point
probe_insertion_point = plot3(gui_data.handles.axes_atlas,...
    trajectory_top(1),trajectory_top(2), ...
    trajectory_top(3),'.r','MarkerSize',30);

% Set up click-to-select (probe line or area axes)
set(probe_line,'ButtonDownFcn',{@select_probe,probe_atlas_gui});
set(probe_line,'Tag','rotate_clickable'); % (even during rotate3d)

% Store probe data and axes
gui_data.probe(new_probe_idx).trajectory = trajectory_line; % Trajectory line on 3D atlas
gui_data.probe(new_probe_idx).reference_vector = shank_vector; % Default probe position
gui_data.probe(new_probe_idx).line = probe_line; % Probe reference line on 3D atlas
gui_data.probe(new_probe_idx).insertion_point = probe_insertion_point; % Probe reference line on 3D atlas
gui_data.probe(new_probe_idx).length = probe_length; % Length of probe
gui_data.probe(new_probe_idx).dv = probe_length;
gui_data.probe(new_probe_idx).angle = [0;90;0]; % azimuth, elevation, rotation
gui_data.probe(new_probe_idx).type = probe_type;
gui_data.probe(new_probe_idx).ref_shank = 1;

% Set default recording slot (order of creation)
gui_data.probe(new_probe_idx).recording_slot = new_probe_idx;

% Update guidata
guidata(probe_atlas_gui,gui_data);

% Select probe
select_probe(gui_data.probe(new_probe_idx).line,[],probe_atlas_gui)

% Update probe areas and coordinates
update_probe_areas_coordinates(probe_atlas_gui);

% Update slice for newly selected probe
update_slice(probe_atlas_gui);

% Make GUI the current figure (not the toolbar)
figure(probe_atlas_gui);

end

function probe_remove(~,~,probe_atlas_gui)
% Remove probe

% Get guidata
gui_data = guidata(probe_atlas_gui);

% If there are no probes, don't do anything
if ~isfield(gui_data,'probe') || isempty(gui_data.probe)
    return
end

% Delete selected probe graphics
% (note: needed isgraphics & isa, because isgraphics doesn't distinguish
% between a handle and a double with the same value)
probe_fieldnames = fieldnames(gui_data.probe(gui_data.selected_probe));
probe_isgraphics = cellfun(@(x) ...
    any(isgraphics(gui_data.probe(gui_data.selected_probe).(x)(:))) & ...
    ~any(isa(gui_data.probe(gui_data.selected_probe).(x)(:),'double')) ,probe_fieldnames);
cellfun(@(x) delete(gui_data.probe(gui_data.selected_probe).(x)), ...
    probe_fieldnames(probe_isgraphics));

% Remove selected probe data
gui_data.probe(gui_data.selected_probe) = [];

% Update guidata
guidata(probe_atlas_gui,gui_data);

if ~isempty(gui_data.probe)
    % If there are remaining probes, auto-select first probe
    select_probe(gui_data.probe(1).line,[],probe_atlas_gui);
    update_probe_areas_coordinates(probe_atlas_gui);
    update_slice(probe_atlas_gui);
else
    % If there are no probes, clear selected and update text
    set(gui_data.probe_coordinates_text,'String','No probe selected');
    gui_data.selected_probe = [];

    % Update guidata
    guidata(probe_atlas_gui,gui_data);
end


end

function set_probe_recording_slot(~,~,probe_atlas_gui)
% Set probe properties

% Get guidata
gui_data = guidata(probe_atlas_gui);
n_probes = length(gui_data.probe);

% Create editable properties box
probe_slot_fig = uifigure('Name','Set probe properties');
probe_slot_grid = uigridlayout(probe_slot_fig,[2,2]);
probe_slot_grid.RowHeight = {'7x','1x'};

probe_recording_slots = num2cell(vertcat(gui_data.probe.recording_slot));
probe_types = {gui_data.probe.type}';
probe_properties = [probe_types,probe_recording_slots];

probe_properties_table = uitable(probe_slot_grid, ...
    'ColumnName',{'Probe type','Recording slot'}, ...
    'ColumnFormat',{'char','numeric'}, ...
    'ColumnEditable',[false,true], ...
    'RowName',arrayfun(@(x) sprintf('Probe %d',x),1:n_probes,'uni',false), ...
    'Data',probe_properties);
probe_properties_table.Layout.Column = [1,2];
uibutton(probe_slot_grid,'push', ...
    'Text','Save','ButtonPushedFcn',{@set_probe_recording_slot_save,probe_atlas_gui});
uibutton(probe_slot_grid,'push', ...
    'Text','Cancel','ButtonPushedFcn',@set_probe_recording_slot_cancel);

% Probe properties box functions
    function set_probe_recording_slot_save(obj,eventdata,probe_atlas_gui)
        % Get guidata
        gui_data = guidata(probe_atlas_gui);

        % Set recording slots
        [gui_data.probe.recording_slot] = deal(obj.Parent.Children(1).Data{:,2});

        % Update guidata
        guidata(probe_atlas_gui,gui_data);

        % Close properties box
        close(obj.Parent.Parent);
    end
    function set_probe_recording_slot_cancel(obj,eventdata)
        % Close properties box
        close(obj.Parent.Parent);
    end
end


function set_bregma_lambda_distance(h,eventdata,probe_atlas_gui)

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Input bregma-lambda distance (default is standard average)
bregma_lambda_distance_new = ...
    cellfun(@str2num,inputdlg('Bregma-Lambda distance (mm):','', ...
    1,{num2str(gui_data.bregma_lambda_distance_avg)}));

update_brain_scale(probe_atlas_gui,bregma_lambda_distance_new);

end


function set_atlas_transform(h,eventdata,probe_atlas_gui,atlas_transform)
% Switch the CCF -> stereotaxic transform (MRI or Paxinos & Franklin).
% Stereotaxic probe coordinates are kept, the brain is redrawn under them
% (same behaviour as changing the bregma-lambda distance).

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Set menu checkmarks
set(h.Parent.Children,'Checked','off');
h.Checked = 'on';

% Keep a user-set bregma-lambda distance, otherwise use the new atlas average
[gui_data.ccf_bregma_tform_ref,bregma_lambda_distance_avg_new,gui_data.atlas_warp] = ...
    make_ccf_bregma_tform(atlas_transform);
if gui_data.bregma_lambda_distance_curr == gui_data.bregma_lambda_distance_avg
    bregma_lambda_distance = bregma_lambda_distance_avg_new;
else
    bregma_lambda_distance = gui_data.bregma_lambda_distance_curr;
end
gui_data.bregma_lambda_distance_avg = bregma_lambda_distance_avg_new;
gui_data.atlas_transform = atlas_transform;
guidata(probe_atlas_gui,gui_data);

% Apply scaling with the new reference transform and redraw
update_brain_scale(probe_atlas_gui,bregma_lambda_distance);

end


function [ccf_bregma_tform,bregma_lambda_distance_avg,atlas_warp] = make_ccf_bregma_tform(atlas_transform)
% Build the CCF (10um voxels, [ML,AP,DV]) -> bregma (mm, [ML,AP,DV]) transform
% Matrix = translation(-bregma) * scale * AP rotation (row-vector affine3d)
% atlas_warp (optional, [] if none): smooth corrections applied after the
% affine, in bregma space (see atlas_warp_forward / atlas_warp_inverse)

atlas_warp = [];

switch atlas_transform
    case 'MRI'
        % Average bregma-lambda distance (approximation)
        bregma_lambda_distance_avg = 4.1;
        % Bregma: AP/ML from Paxinos, DV from rough MRI estimate
        bregma_ccf = [570.5,520,44]; % [ML,AP,DV]
        % Scaling "Toronto MRI transform"
        scale = [0.952,1.031,0.885]; % [ML,AP,DV]
        % Rotation from IBL estimate: ~5 deg between planned and histology
        % probe angles, measured in the unscaled CCF (IBL et al. 2025, eLife,
        % Fig 2f). The rotation is applied after the scaling, which squashes
        % DV more than AP, so 5.82 deg here gives the IBL 5 deg in the CCF.
        ap_rotation = 5.82;

        % AP-dependent plane tilt from an in-skull MRI atlas. The single
        % rotation above gives coronal planes tilted +5.0 deg in the CCF.
        % The Duke DMBA (Mansour et al. 2025: in-skull MRI, template built
        % independently of the CCF, bregma-lambda level from micro-CT),
        % registered to the CCF region by region, gives ~+6 deg through the
        % forebrain and midbrain, falling to ~+3 deg in the hindbrain. This
        % table adds the difference (smoothed ~0.75 mm, held flat anterior of
        % bregma +3.5, where the Duke olfactory bulb does not register, and
        % beyond -7.5), pivoting about DV = 3 mm. Effect: <=0.1 mm AP at the
        % dorsal/ventral brain surface. (Perens et al. 2023 gives ~1.5-2 deg
        % less, but was registered to the CCF and places lambda ~0.7 mm
        % further caudal on the brain.)
        plate_ap = -9:0.5:5; % bregma AP (mm)
        tilt = [-2.562,-2.562,-2.562,-2.562,-2.562,-2.289,-2.069,-1.882, ...
            -1.592,-1.094,-0.44,0.234,0.81,1.244,1.527,1.642,1.563,1.354, ...
            1.228,1.376,1.734,2.038,2.015,1.509,0.556,-0.658,-1.337,-1.337,-1.337];
        n = numel(plate_ap);
        atlas_warp.ap_grid = plate_ap;
        atlas_warp.tilt = tilt;
        [atlas_warp.gML,atlas_warp.gDV] = deal(ones(1,n));
        [atlas_warp.fDV,atlas_warp.hAP,atlas_warp.taper,atlas_warp.taper2, ...
            atlas_warp.dML,atlas_warp.bulge] = deal(zeros(1,n));
        atlas_warp.inv_ap_a = linspace(plate_ap(1)-3,plate_ap(end)+3,6000);
        atlas_warp.inv_ap = atlas_warp.inv_ap_a;

    case 'Paxinos'
        % Fit of CCF to Paxinos & Franklin 3rd ed (2007). Paxinos geometry
        % from all 100 coronal plates (calibrated from the plate rulers):
        % brain outline, filled ventricles, hippocampal cell layers and
        % cerebellar white matter, registered to the matching CCF structures,
        % with the plate<->CCF slice matches from Chon et al. 2019 (Nat Commun).
        % An affine base is followed by corrections fitted separately for each
        % plate (prioritising the outline) and linearly interpolated between
        % plates: ML/DV scale, DV offset, AP shift, plane tilt, ML offset,
        % width change with depth (taper, taper2) and height change with ML
        % (bulge). Median outline error per plate ~56 um (smooth fit ~84 um,
        % MRI transform ~264 um); between plates ~68 um. Matches the
        % fixed-tissue atlas, not the live brain.
        % Bregma-lambda: bregma 3.80 mm rostral, lambda 0.41 mm caudal to
        % the interaural line in the atlas.
        bregma_lambda_distance_avg = 4.21;
        % Bregma (DV = skull surface reference of the atlas)
        bregma_ccf = [568.783,531.246,20.6654]; % [ML,AP,DV]
        scale = [0.879499,0.977816,0.816141]; % [ML,AP,DV]
        ap_rotation = -0.175253;

        % Per-plate corrections at the Paxinos plate AP positions (bregma mm,
        % ascending), linear between plates, constant beyond the end plates.
        % Plates behind -7.4 mm (beyond the end of the CCF volume) are not
        % used, so the last valid plate's correction holds behind it.
        % Plane tilt is limited between neighbouring plates so that section
        % planes never cross (no folding) for DV -1..7 mm.
        plate_ap = [-7.32,-7.2,-7.08,-6.96,-6.84,-6.72,-6.64,-6.48,-6.36,-6.24,-6.12, ...
            -6,-5.88,-5.8,-5.68,-5.52,-5.4,-5.34,-5.2,-5.02,-4.96,-4.84,-4.72, ...
            -4.6,-4.48,-4.36,-4.24,-4.16,-4.04,-3.88,-3.8,-3.64,-3.52,-3.4, ...
            -3.28,-3.16,-3.08,-2.92,-2.8,-2.7,-2.54,-2.46,-2.3,-2.18,-2.06, ...
            -1.94,-1.82,-1.7,-1.58,-1.46,-1.34,-1.22,-1.06,-0.94,-0.82,-0.7, ...
            -0.58,-0.46,-0.34,-0.22,-0.1,0.02,0.14,0.26,0.38,0.5,0.62,0.74, ...
            0.86,0.98,1.1,1.18,1.34,1.42,1.54,1.7,1.78,1.94,1.98,2.1,2.22, ...
            2.34,2.46,2.58,2.68,2.8,2.96,3.08,3.2,3.56,3.92,4.28];
        gML = [0.926036,0.843464,0.928389,0.948018,0.966023,0.953905,0.958055, ...
            0.976674,0.965604,0.966927,0.980442,0.979237,0.94943,0.95736, ...
            0.970277,0.996421,1.00202,0.99967,1.051,1.00175,1.00961,1.00302, ...
            1.02364,1.03217,1.01818,1.01072,1.00684,1.00074,0.98316,0.981447, ...
            0.988411,0.983913,0.976519,0.991387,0.984765,0.982524,0.986507, ...
            0.987527,1.03257,1.04325,1.02371,1.01736,1.03341,1.00295,0.989715, ...
            0.977977,0.978555,0.961039,0.955751,0.9732,0.969384,0.962672, ...
            0.979591,0.995226,1.00178,0.991489,1.02685,1.0052,1.00373,1.00231, ...
            1.00486,1.01853,1.01391,1.00994,0.999469,1.00441,0.992714, ...
            0.994489,0.984548,0.97787,0.964694,0.978655,0.955197,0.975317, ...
            0.98914,0.982023,1.0093,1.06096,0.961787,0.961042,0.953897, ...
            0.949913,0.972782,1.01454,1.03479,1.07231,1.02448,1.0474,0.987011, ...
            0.908835,0.911895,0.855865];
        gDV = [0.950043,0.936616,0.947818,0.947622,0.96228,0.952183,0.965827, ...
            0.958073,0.972356,0.970171,0.955287,0.967868,0.98318,0.973656, ...
            0.995856,0.99229,1.01689,1.02797,0.991425,1.02243,1.02584, ...
            0.983052,0.986874,0.997154,0.976509,1.00011,0.986386,0.982542, ...
            0.977157,0.950618,0.978206,0.993012,0.981815,0.986179,1.03366, ...
            1.02628,1.02677,1.01307,1.0098,0.997753,1.00315,0.979891,0.985449, ...
            0.978507,0.975894,0.996246,0.970306,0.976688,0.971791,0.979589, ...
            0.984266,0.993626,1.00317,0.970894,0.995634,0.997191,1.01811, ...
            0.98929,1.00336,1.00862,1.00323,1.00093,1.07416,1.01253,1.01254, ...
            1.00543,1.01437,1.02197,1.00175,1.01723,0.996954,0.99339,1.00611, ...
            1.00507,1.01406,1.01568,1.0731,1.07435,1.00999,1.03464,1.03912, ...
            1.02205,1.01921,1.06186,1.04254,1.04398,1.05553,1.12563,1.03339, ...
            1.00223,1.02263,0.980523];
        fDV = [0.550484,0.583514,0.554291,0.531568,0.447375,0.485044,0.420825, ...
            0.457785,0.423179,0.467391,0.523139,0.461683,0.392034,0.411854, ...
            0.264278,0.25768,0.207063,0.208254,0.327171,0.197444,0.147774, ...
            0.217687,0.175439,0.138019,0.204358,0.140167,0.20864,0.252351, ...
            0.201185,0.258081,0.204406,0.243086,0.233037,0.243367,0.200511, ...
            0.302765,0.29333,0.317673,0.267668,0.357126,0.181415,0.401206, ...
            0.334287,0.321994,0.328422,0.302087,0.288124,0.299994,0.276564, ...
            0.244306,0.259817,0.193872,0.0991038,0.221568,0.170962,0.0944652, ...
            0.0536533,0.15933,0.170157,0.118208,0.131597,0.174455,-0.117465, ...
            0.114862,0.100285,0.094199,-0.0179899,-0.0142671,0.0138925, ...
            -0.060042,0.000501056,-0.0271424,-0.0825003,-0.0885614,-0.160281, ...
            -0.187524,-0.410523,-0.406651,-0.340104,-0.457147,-0.451592, ...
            -0.430404,-0.494522,-0.670711,-0.598252,-0.656061,-0.652319, ...
            -0.845116,-0.965784,-1.05239,-1.21404,-1.10519];
        hAP = [0.0410467,-0.0549533,-0.150953,-0.175076,-0.18163,-0.174734, ...
            -0.209723,-0.20286,-0.169352,-0.164634,-0.244698,-0.203226, ...
            -0.206105,-0.20715,-0.225843,-0.202796,-0.0886578,-0.136658, ...
            -0.150194,-0.235615,-0.283615,-0.298563,-0.344157,-0.2677, ...
            -0.213402,-0.212156,-0.224769,-0.221624,-0.244279,-0.21472, ...
            -0.278708,-0.167005,-0.110408,-0.0440128,0.0476872,-0.0483128, ...
            -0.0126791,0.0185321,-0.0460846,-0.126085,-0.00542976,-0.0694298, ...
            -0.0171077,0.0131301,0.00710775,0.0521184,0.0102789,0.0424415, ...
            -0.00630556,-0.0237238,0.0116989,0.0260231,0.0438698,0.0443914, ...
            0.0169092,0.045451,0.125156,0.0291557,0.0294005,0.0684411, ...
            0.079886,0.0894042,0.125978,0.0814534,0.0841863,0.0946406, ...
            0.109608,0.107856,0.12342,0.107951,0.130225,0.124925,0.155089, ...
            0.128875,0.11019,0.0795201,0.163144,0.147425,0.146493,0.0776379, ...
            0.0801791,0.0938707,0.146511,0.103384,0.114916,0.0942642,0.121271, ...
            0.105329,0.188255,0.186023,0.108207,0.118593];
        tilt = [-7.54947,-6.93188,-7.88036,-7.23582,-7.27777,-7.13025,-6.94076, ...
            -5.92455,-6.31577,-5.88975,-6.19498,-6.14476,-6.54627,-6.49689, ...
            -5.58254,-5.04371,-5.78821,-5.14949,-4.62581,-5.11698,-4.58735, ...
            -4.96163,-5.33347,-4.476,-4.47557,-4.17021,-4.36126,-4.68204, ...
            -4.32524,-3.50526,-4.36064,-2.74638,-2.82259,-1.53535,-1.81962, ...
            -1.58099,-0.859651,-1.96545,-2.42104,-1.34794,-1.20098,-0.341719, ...
            0.0722927,-0.502507,-0.478118,0.104685,0.43188,-0.121847,0.113796, ...
            -0.0229534,0.94769,0.795754,1.05364,1.10184,0.823358,1.09659, ...
            1.72052,1.32251,1.70986,1.85796,2.10494,2.20587,2.69729,2.36604, ...
            2.88846,3.08619,3.08447,3.47166,3.49683,3.66519,3.97846,3.85527, ...
            4.14667,4.13496,4.51359,4.86603,4.91648,5.29575,5.17758,5.2205, ...
            5.65852,6.08251,5.81583,6.08104,6.05172,6.26001,6.57543,6.97303, ...
            6.86009,7.74336,7.61917,9.23178];
        taper = [0.0226816,0.0333507,0.0056154,0.0198256,0.0133659,0.0135, ...
            -0.000288487,-0.0118536,-0.0186708,0.00398791,0.0124275,0.0118591, ...
            0.0102909,-0.00311441,0.00147876,0.0020111,-0.00103403,0.00137802, ...
            -0.0397554,-0.0409072,-0.0349303,-0.0419527,-0.0484816,-0.0438001, ...
            -0.0301549,-0.0323579,-0.0272864,-0.0243441,-0.0380425,-0.0250926, ...
            -0.0128275,-0.00195225,0.00189318,-0.0035451,0.016032,0.0340209, ...
            0.0394105,0.020156,0.0201227,0.0324353,0.0218455,0.02015, ...
            0.0265645,0.0331449,0.0112865,0.0208492,0.00204127,0.0179207, ...
            0.00913849,0.0119869,0.00429376,0.0245435,0.0161572,0.0121327, ...
            0.0128734,0.00618519,0.00262032,0.0106658,0.00261047,0.00114597, ...
            0.00463749,0.00205576,0.00997761,0.0044194,0.000441821,0.0035428, ...
            0.000733908,-0.00289226,-0.00403709,-0.005094,-0.00169515, ...
            -0.000120531,-0.000704939,-0.000851594,0.000586257,-0.00207074, ...
            -0.00371585,-0.00302406,-0.000622223,-0.0164731,-0.0116745, ...
            -0.00800898,-0.00139516,-0.00860314,-0.00768623,-0.0182536, ...
            -0.0382441,-0.044137,-0.00643938,0.0143005,0.000937667,-0.0327932];
        dML = [-0.00571643,0.0199028,-0.00138104,0.0158428,0.01121,0.02829, ...
            0.0110451,-0.00332104,-0.0134566,-0.0114997,-0.00873165, ...
            -0.00560245,-0.0139071,0.0219174,0.0292722,0.0459167,0.0303477, ...
            0.00143106,0.0295161,0.0191053,0.0351829,0.0691671,0.0335464, ...
            0.0286186,0.0363413,0.0497205,0.0427248,0.0698593,0.0243769, ...
            0.0260125,0.0149616,0.0318085,0.0111364,0.0228986,-0.00910759, ...
            -0.00528875,0.012391,0.0514827,-0.00829336,-0.00457635, ...
            -0.00278114,-0.0365907,-0.0389821,-0.0210769,-0.0117521, ...
            -0.0198306,-0.0137134,-0.0114628,-0.0122672,-0.0131428,-0.0121223, ...
            -0.0212419,-0.019201,-0.0496377,-0.0409089,-0.0270734,-0.00985208, ...
            -0.0261356,0.00379603,0.0096369,-0.00760489,-0.0111045,-0.015193, ...
            -0.00954594,-0.0190387,-0.0377569,0.0111118,-0.0579771,-0.0158676, ...
            -0.0262836,-0.0012149,-0.0076734,-0.0192623,0.00899923,0.00748564, ...
            0.00620903,0.0156802,0.0472156,0.0358067,0.0604579,0.0798232, ...
            0.107425,0.108652,0.0507942,0.0238773,0.0205852,0.0399568, ...
            0.00923307,-0.015738,-0.00890267,0.05324,0.0469097];
        taper2 = [0.0154157,0.0373643,0.00968559,0.00357878,0.00126853,-0.00128178, ...
            0.00628806,0.00889777,0.0090163,0.0110745,0.0107061,0.0107647, ...
            0.0117248,0.00838462,0.00378799,-0.00351691,-0.00911163, ...
            -0.0100763,-0.0101089,0.00206328,-0.00470012,-0.00478966, ...
            -0.0108335,-0.00741464,-0.00752127,-0.0052147,-0.00340731, ...
            -0.00468615,0.00107098,0.000801627,-0.000648114,-0.0049759, ...
            -0.00213742,-0.000978952,-0.00230461,-0.00188811,-0.00241264, ...
            0.00146043,-0.00273773,-0.00127767,-0.00467608,0.00667929, ...
            0.000948969,0.000588509,0.00704325,0.000869013,0.00445059, ...
            0.00302733,0.00315728,0.00261972,0.0043025,-0.00224948, ...
            -0.000401734,0.000112914,0.00156007,0.00356067,0.00706041, ...
            0.00561165,0.00538564,0.00508501,0.00771589,0.00588083,0.00878966, ...
            0.00667149,0.00541985,0.00736519,0.00634928,0.0123249,0.0104885, ...
            0.0119262,0.0121672,0.00846877,0.00990525,0.011534,0.0109607, ...
            0.00962492,0.0132136,0.0152563,0.00960896,0.00431863,6.08126e-05, ...
            0.00346311,0.00419938,0.00925216,0.00339885,-0.00134854, ...
            -0.00349724,-0.000265276,0.00325384,-0.00189822,0.0226954, ...
            0.0107361];
        bulge = [-0.01408,-0.0097832,0.0112567,0.00115478,0.00467978,-0.000931611, ...
            -0.000666118,-0.00123014,-0.00572266,-0.00795237,-0.00684509, ...
            -0.00898831,-0.013058,-0.0113994,-0.00843827,-0.0131812, ...
            -0.0124554,-0.0125166,-0.00106463,0.0195864,0.0213793,0.023352, ...
            0.0306879,0.0326839,0.0263395,0.0221839,0.0189689,0.0224759, ...
            0.0321244,0.0225633,0.0151643,0.00158223,0.00362331,0.00300374, ...
            -0.0148473,-0.0278165,-0.0350003,-0.0190788,-0.0145478,-0.0244462, ...
            -0.010491,-0.0240736,-0.0212398,-0.0234275,-0.0153488,-0.0194511, ...
            -0.00517657,-0.0120038,-0.00719129,-0.00615942,-0.00191687, ...
            -0.00860741,-0.000639473,-0.00240123,-0.00342929,0.000553482, ...
            0.000872589,-0.00532506,0.000662009,-0.00142342,-0.00192966, ...
            -0.000966716,-0.00320137,-0.00364493,-0.00316432,-0.00471359, ...
            0.00133362,-0.00384051,-0.00345544,-0.000441147,-0.00459279, ...
            -0.00543946,-0.00315493,-0.00274629,-0.00175276,-0.00273466, ...
            -0.00418484,-0.00296715,-0.0072795,-0.00917251,-0.0183493, ...
            -0.0169494,-0.00569072,0.000596278,0.00185158,0.0137086,0.0162257, ...
            0.0282194,0.00992191,0.00454723,-0.00394212,-3.96044e-05];

        atlas_warp.ap_grid = plate_ap;
        atlas_warp.gML = gML';       % ML scale
        atlas_warp.gDV = gDV';       % DV scale
        atlas_warp.fDV = fDV';       % DV offset (mm)
        atlas_warp.hAP = hAP';       % AP shift (mm)
        atlas_warp.tilt = tilt';     % extra plane tilt (deg), about DV = 3 mm
        atlas_warp.taper = taper';   % ML scale change per mm DV (about DV = 3 mm)
        atlas_warp.taper2 = taper2'; % ML scale change per mm^2 DV
        atlas_warp.dML = dML';       % ML offset (mm)
        atlas_warp.bulge = bulge';   % DV offset per mm^2 ML
        % (table to invert ap = ap_a + hAP(ap_a))
        atlas_warp.inv_ap_a = linspace(plate_ap(1)-3,plate_ap(end)+3,6000);
        atlas_warp.inv_ap = atlas_warp.inv_ap_a + ...
            atlas_warp_eval(atlas_warp,atlas_warp.hAP,atlas_warp.inv_ap_a);

    otherwise
        error('Unknown atlas transform: %s',atlas_transform);
end

ccf_translation_tform = eye(4)+[zeros(3,4);-bregma_ccf,0];
% (reflect AP, convert 10um to 1mm)
ccf_scale_tform = eye(4).*[scale.*[1,-1,1]./100,1]';
ccf_rotation_tform = ...
    [1 0 0 0; ...
    0 cosd(ap_rotation) -sind(ap_rotation) 0; ...
    0 sind(ap_rotation) cosd(ap_rotation) 0; ...
    0 0 0 1];

ccf_bregma_tform = affine3d(ccf_translation_tform*ccf_scale_tform*ccf_rotation_tform);

end


function v = atlas_warp_eval(warp,table,ap)
% Evaluate a tabulated correction at Paxinos AP (clamped to the table range)
ap_c = min(max(ap,warp.ap_grid(1)),warp.ap_grid(end));
v = reshape(interp1(warp.ap_grid,table(:),ap_c(:),'linear'),size(ap));
end


function P = atlas_warp_forward(warp,P)
% Affine-bregma [ML,AP,DV] -> corrected bregma (atlas_warp, see make_ccf_bregma_tform)
ml_a = P(:,1); ap_a = P(:,2); dv_a = P(:,3);
ev = @(table,ap) atlas_warp_eval(warp,table,ap);
ap0 = ap_a + ev(warp.hAP,ap_a);
ap = ap0; ml = ml_a.*ev(warp.gML,ap);
for iter = 1:40 % fixed point: AP shift depends on depth, depth on ML (bulge)
    ap_prev = ap; ml_prev = ml;
    dv = dv_a.*ev(warp.gDV,ap) + ev(warp.fDV,ap) + ev(warp.bulge,ap).*ml.^2;
    ap = ap0 + tand(ev(warp.tilt,ap)).*(dv-3);
    e = dv-3;
    ml = ml_a.*ev(warp.gML,ap).*(1 + ev(warp.taper,ap).*e + ev(warp.taper2,ap).*e.^2) + ev(warp.dML,ap);
    if max(abs([ap-ap_prev;ml-ml_prev])) < 1e-7; break; end % converged (mm)
end
dv = dv_a.*ev(warp.gDV,ap) + ev(warp.fDV,ap) + ev(warp.bulge,ap).*ml.^2;
P = [ml,ap,dv];
end


function P = atlas_warp_inverse(warp,P)
% Corrected bregma [ML,AP,DV] -> affine-bregma (exact inverse of atlas_warp_forward)
ml = P(:,1); ap = P(:,2); dv = P(:,3);
ev = @(table,ap) atlas_warp_eval(warp,table,ap);
e = dv-3;
ap_s = ap - tand(ev(warp.tilt,ap)).*e;
ap_a = interp1(warp.inv_ap,warp.inv_ap_a,ap_s,'linear','extrap');
ml_a = (ml-ev(warp.dML,ap))./(ev(warp.gML,ap).*(1 + ev(warp.taper,ap).*e + ev(warp.taper2,ap).*e.^2));
dv_a = (dv-ev(warp.fDV,ap)-ev(warp.bulge,ap).*ml.^2)./ev(warp.gDV,ap);
P = [ml_a,ap_a,dv_a];
end


function varargout = ccf2bregma(gui_data,varargin)
% CCF [ML,AP,DV] (10um voxels) -> bregma mm [ML,AP,DV]
% Call as ccf2bregma(gui_data,XYZ) with N x 3 points, or
% [ml,ap,dv] = ccf2bregma(gui_data,ml,ap,dv) with arrays of any size
[P,sz] = pack_points(varargin{:});
P = transformPointsForward(gui_data.ccf_bregma_tform_ref,P);
if ~isempty(gui_data.atlas_warp)
    P = atlas_warp_forward(gui_data.atlas_warp,P);
end
P = P*gui_data.mouse_scale;
varargout = unpack_points(P,sz,nargout);
end


function varargout = bregma2ccf(gui_data,varargin)
% Bregma mm [ML,AP,DV] -> CCF [ML,AP,DV] (10um voxels); inverse of ccf2bregma
[P,sz] = pack_points(varargin{:});
P = P/gui_data.mouse_scale;
if ~isempty(gui_data.atlas_warp)
    P = atlas_warp_inverse(gui_data.atlas_warp,P);
end
P = transformPointsInverse(gui_data.ccf_bregma_tform_ref,P);
varargout = unpack_points(P,sz,nargout);
end


function [P,sz] = pack_points(varargin)
if numel(varargin) == 1
    P = varargin{1}; sz = [];
else
    sz = size(varargin{1});
    P = [varargin{1}(:),varargin{2}(:),varargin{3}(:)];
end
end


function out = unpack_points(P,sz,n_out)
if isempty(sz)
    out = {P};
else
    out = {reshape(P(:,1),sz),reshape(P(:,2),sz),reshape(P(:,3),sz)};
end
out = out(1:max(n_out,1));
end

function add_area_list(h,eventdata,probe_atlas_gui)
% List all CCF areas, draw selected

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Prompt for which structures to show (only structures which are
% labelled in the slice-spacing downsampled annotated volume)
slice_spacing = 10;

% Sort by alphabetical order and display list
[~,area_sort_idx] = sort(gui_data.st.safe_name);
plot_structure = area_sort_idx(listdlg('PromptString','Select a structure to plot:', ...
    'ListString',gui_data.st.safe_name(area_sort_idx),'ListSize',[520,500], ...
    'SelectionMode','single'));

% Draw areas
draw_areas(probe_atlas_gui,plot_structure);

end

function add_area_search(h,eventdata,probe_atlas_gui)
% Search all CCF areas, draw selected

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Prompt for which structures to show (only structures which are
% labelled in the slice-spacing downsampled annotated volume)
slice_spacing = 10;
parsed_structures = unique(reshape(gui_data.av(1:slice_spacing:end, ...
    1:slice_spacing:end,1:slice_spacing:end),[],1));

structure_search = lower(inputdlg('Search structures'));
structure_match = find(contains(lower(gui_data.st.safe_name),structure_search));
% list_structures = intersect(parsed_structures,structure_match);
% (change: show all structures even if not parsed to allow hierarchy)
list_structures = structure_match;

plot_structure_parsed = listdlg('PromptString','Select a structure to plot:', ...
    'ListString',gui_data.st.safe_name(list_structures),'ListSize',[520,500], ...
    'SelectionMode','single');
plot_structure = list_structures(plot_structure_parsed);

% Draw areas
draw_areas(probe_atlas_gui,plot_structure);

end

function add_area_hierarchy(h,eventdata,probe_atlas_gui)
% Explore CCF hierarchy, draw selected

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Bring up hierarchical selector
plot_structure = hierarchical_select(gui_data.st);

% Draw areas
draw_areas(probe_atlas_gui,plot_structure);

end

function draw_areas(probe_atlas_gui,plot_structure)

% Get guidata
gui_data = guidata(probe_atlas_gui);

if ~isempty(plot_structure)

    curr_structure_plot_idx = min([ ...
        find(gui_data.structure_plot_idx == plot_structure), ...
        length(gui_data.structure_plot_idx)+1]);

    % If the plot structure already exists, remove and redraw it
    if any(gui_data.structure_plot_idx == plot_structure)
        delete(gui_data.handles.structure_patch(curr_structure_plot_idx))
        gui_data.structure_plot_idx(curr_structure_plot_idx) = [];
        gui_data.handles.structure_patch(curr_structure_plot_idx) = [];
    end

    % Get all areas within and below the selected hierarchy level
    plot_structure_id = gui_data.st.structure_id_path{plot_structure};
    plot_ccf_idx = find(cellfun(@(x) contains(x,plot_structure_id), ...
        gui_data.st.structure_id_path));

    % Plot the structure
    atlas_downsample = 5; % (downsample atlas to make this faster)

    [ap_grid_ccf,dv_grid_ccf,ml_grid_ccf] = ...
        ndgrid(1:atlas_downsample:size(gui_data.av,1), ...
        1:atlas_downsample:size(gui_data.av,2), ...
        1:atlas_downsample:size(gui_data.av,3));

    [ml_grid_bregma,ap_grid_bregma,dv_grid_bregma] = ...
        ccf2bregma(gui_data, ...
        ml_grid_ccf,ap_grid_ccf,dv_grid_ccf);

    structure_3d = isosurface(ml_grid_bregma,ap_grid_bregma,dv_grid_bregma, ...
        ismember(gui_data.av(1:atlas_downsample:end, ...
        1:atlas_downsample:end,1:atlas_downsample:end),plot_ccf_idx),0);

    structure_alpha = 0.2;
    plot_structure_color = hex2dec(reshape(gui_data.st.color_hex_triplet{plot_structure},2,[])')./255;

    gui_data.structure_plot_idx(curr_structure_plot_idx) = plot_structure;
    gui_data.handles.structure_patch(curr_structure_plot_idx) = patch(gui_data.handles.axes_atlas, ...
        'Vertices',structure_3d.vertices, ...
        'Faces',structure_3d.faces, ...
        'FaceColor',plot_structure_color,'EdgeColor','none', ...
        'FaceAlpha',structure_alpha,'PickableParts','none');

end

% Upload gui_data
guidata(probe_atlas_gui,gui_data);

end

function remove_area(h,eventdata,probe_atlas_gui)
% Remove previously drawn areas

% Get guidata
gui_data = guidata(probe_atlas_gui);

if ~isempty(gui_data.structure_plot_idx)
    remove_structures = listdlg('PromptString','Select a structure to remove:', ...
        'ListString',gui_data.st.safe_name(gui_data.structure_plot_idx));
    delete(gui_data.handles.structure_patch(remove_structures))
    gui_data.structure_plot_idx(remove_structures) = [];
    gui_data.handles.structure_patch(remove_structures) = [];
end

% Upload gui_data
guidata(probe_atlas_gui,gui_data);
end

function set_areas_probe(h,eventdata,probe_atlas_gui)
% Get guidata
gui_data = guidata(probe_atlas_gui);

% Set name convention and check menu
h.Checked = 'on';
gui_data.display_areas = 'probe';

% Uncheck other options (mutually exclusive menu)
alt_menu_options = get(h.Parent,'Children');
set(alt_menu_options(alt_menu_options ~= h),'Checked','off');

% Update gui_data and area names
guidata(probe_atlas_gui, gui_data);
update_probe_areas_coordinates(probe_atlas_gui);
end

function set_areas_trajectory(h,eventdata,probe_atlas_gui)
% Get guidata
gui_data = guidata(probe_atlas_gui);

% Set name convention and check menu
h.Checked = 'on';
gui_data.display_areas = 'trajectory';

% Uncheck other options (mutually exclusive menu)
alt_menu_options = get(h.Parent,'Children');
set(alt_menu_options(alt_menu_options ~= h),'Checked','off');

% Update gui_data and area names
guidata(probe_atlas_gui, gui_data);
update_probe_areas_coordinates(probe_atlas_gui);
end

function set_name_acronym(h,eventdata,probe_atlas_gui)
% Get guidata
gui_data = guidata(probe_atlas_gui);

% Set name convention and check menu
h.Checked = 'on';
gui_data.display_region_name = 'acronym';

% Uncheck other options (mutually exclusive menu)
alt_menu_options = get(h.Parent,'Children');
set(alt_menu_options(alt_menu_options ~= h),'Checked','off');

% Update gui_data and area names
guidata(probe_atlas_gui, gui_data);
update_probe_areas_coordinates(probe_atlas_gui);
end

function set_name_full(h,eventdata,probe_atlas_gui)
% Get guidata
gui_data = guidata(probe_atlas_gui);

% Set name convention and check menu
h.Checked = 'on';
gui_data.display_region_name = 'safe_name';

% Uncheck other options (mutually exclusive menu)
alt_menu_options = get(h.Parent,'Children');
set(alt_menu_options(alt_menu_options ~= h),'Checked','off');

% Update gui_data and area names
guidata(probe_atlas_gui, gui_data);
update_probe_areas_coordinates(probe_atlas_gui);
end


function visibility_av_slice(h,eventdata,probe_atlas_gui)
% Get guidata
gui_data = guidata(probe_atlas_gui);

% If no probes are selected, do nothing
if ~isfield(gui_data,'selected_probe') || isempty(gui_data.selected_probe)
    return
end

switch h.Checked; case 'on'; new_visibility = 'off'; case 'off'; new_visibility = 'on'; end;
set(gui_data.handles.slice_plot,'Visible',new_visibility);

% Set slice data to AV
gui_data.handles.slice_volume = 'av';

% Set menu item check
h.Checked = new_visibility;

% Uncheck other options (mutually exclusive menu)
alt_menu_options = get(h.Parent,'Children');
set(alt_menu_options(alt_menu_options ~= h),'Checked','off');

% Update gui_data and slice
guidata(probe_atlas_gui, gui_data);
update_slice(probe_atlas_gui);

end

function visibility_tv_slice(h,eventdata,probe_atlas_gui)
% Get guidata
gui_data = guidata(probe_atlas_gui);

% If no probes are selected, do nothing
if ~isfield(gui_data,'selected_probe') || isempty(gui_data.selected_probe)
    return
end

switch h.Checked; case 'on'; new_visibility = 'off'; case 'off'; new_visibility = 'on'; end;
set(gui_data.handles.slice_plot,'Visible',new_visibility);

% Set slice data to TV
gui_data.handles.slice_volume = 'tv';

% Set menu item check
h.Checked = new_visibility;

% Uncheck other options (mutually exclusive menu)
alt_menu_options = get(h.Parent,'Children');
set(alt_menu_options(alt_menu_options ~= h),'Checked','off');

% Update gui_data and slice
guidata(probe_atlas_gui, gui_data);
update_slice(probe_atlas_gui);

end

function visibility_brain_outline(h,eventdata,probe_atlas_gui)
% Get guidata
gui_data = guidata(probe_atlas_gui);

% Toggle brain outline visibility
switch h.Checked; case 'on'; new_visibility = 'off'; case 'off'; new_visibility = 'on'; end;
set(gui_data.handles.brain_outline,'Visible',new_visibility);

% Set menu item check
h.Checked = new_visibility;

% Upload gui_data
guidata(probe_atlas_gui,gui_data);
end

function visibility_grid(h,eventdata,probe_atlas_gui)
% Get guidata
gui_data = guidata(probe_atlas_gui);

% Toggle grid
switch h.Checked; case 'on'; new_visibility = 'off'; case 'off'; new_visibility = 'on'; end;
set(gui_data.handles.axes_atlas,'Visible',new_visibility);

% Set menu item check
h.Checked = new_visibility;

% Upload gui_data
guidata(probe_atlas_gui,gui_data);
end

function visibility_probe(h,eventdata,probe_atlas_gui)
% Get guidata
gui_data = guidata(probe_atlas_gui);

% Toggle probe visibility
switch h.Checked; case 'on'; new_visibility = 'off'; case 'off'; new_visibility = 'on'; end;
set([gui_data.probe.trajectory],'Visible',new_visibility);
set([gui_data.probe.line],'Visible',new_visibility);
set([gui_data.probe.insertion_point],'Visible',new_visibility);

% Set menu item check
h.Checked = new_visibility;

% Upload gui_data
guidata(probe_atlas_gui,gui_data);
end

function visibility_3d_areas(h,eventdata,probe_atlas_gui)
% Get guidata
gui_data = guidata(probe_atlas_gui);

% Toggle plotted structure visibility
if ~isempty(gui_data.structure_plot_idx)
    switch h.Checked; case 'on'; new_visibility = 'off'; case 'off'; new_visibility = 'on'; end;
    set(gui_data.handles.structure_patch,'Visible',new_visibility);

    % Set menu item check
    h.Checked = new_visibility;
end

% Upload gui_data
guidata(probe_atlas_gui,gui_data);
end

function visibility_darkmode(h,eventdata,probe_atlas_gui)
% Get guidata
gui_data = guidata(probe_atlas_gui);

% Toggle dark mode
switch h.Checked; case 'on'; new_visibility = 'off'; case 'off'; new_visibility = 'on'; end;

switch new_visibility
    case 'on'
        new_bg_color = 'k';
        new_font_color = 'w';
    case 'off'
        new_bg_color = 'w';
        new_font_color = 'k';
end

% Set font colors
set(probe_atlas_gui,'color',new_bg_color)
set(gui_data.handles.axes_probe_areas,'ycolor',new_font_color)
set(gui_data.handles.axes_probe_areas.Title,'color',new_font_color)
set(gui_data.probe_coordinates_text,'color',new_font_color)

% Set menu item check
h.Checked = new_visibility;

% Upload gui_data
guidata(probe_atlas_gui,gui_data);
end


function save_probe_positions(h,eventdata,probe_atlas_gui,save_filename)

% Get guidata
gui_data = guidata(probe_atlas_gui);

n_probes = length(gui_data.probe);

% Get CCF coordinates for the probe (dim x start/end x shank)
probe_positions_ccf = cell(n_probes,1);
for curr_probe = 1:n_probes
     probe_position = permute(cell2mat(permute(get( ...
        gui_data.probe(curr_probe).line, ...
        {'XData','YData','ZData'}),[1,3,2])),[3,2,1]);

     probe_position_ccf_mlapdv = ...
         reshape(bregma2ccf(gui_data, ...
         reshape(probe_position,3,[])')',size(probe_position));

     % (put CCF coordinates into native order [AP,DV,ML] and store)
     probe_position_ccf_apdvml = probe_position_ccf_mlapdv([2,3,1],:);

     probe_positions_ccf{curr_probe} = probe_position_ccf_apdvml;
end

% Get areas along each probe

% (get max length across the brain)
ml_lim = xlim(gui_data.handles.axes_atlas);
ap_lim = ylim(gui_data.handles.axes_atlas);
dv_lim = zlim(gui_data.handles.axes_atlas);
max_brain_length = norm([range(ap_lim);range(dv_lim);range(ml_lim)]);

probe_areas = cell(n_probes,1);
for curr_probe = 1:n_probes

    % Get current probe location
    probe_vector = permute(cell2mat(permute(get( ...
        gui_data.probe(curr_probe).line, ...
        {'XData','YData','ZData'}),[1,3,2])),[2,3,1]);

    n_shanks = size(probe_vector,3);

    shank_areas = cell(n_shanks,1);
    for curr_shank = 1:n_shanks

        shank_vector = probe_vector(:,:,curr_shank);

        shank_sample_coords_bregma = interp1([0,norm(diff(shank_vector,[],1))],shank_vector, ...
            -max_brain_length:0.001:max_brain_length,'linear','extrap');

        % Transform bregma to CCF coordinates and re-order to CCF orientation
        shank_sample_coords_ccf_apmldv = round( ...
            bregma2ccf(gui_data, ...
            shank_sample_coords_bregma));
        shank_sample_coords_ccf = shank_sample_coords_ccf_apmldv(:,[2,3,1]);

        coord_inbounds = find(all(shank_sample_coords_ccf > 0 & ...
            shank_sample_coords_ccf <= size(gui_data.av),2));

        shank_sample_idx_ccf = ...
            sub2ind(size(gui_data.av), ...
            shank_sample_coords_ccf(coord_inbounds,1), ...
            shank_sample_coords_ccf(coord_inbounds,2), ...
            shank_sample_coords_ccf(coord_inbounds,3));

        % Get boundaries of areas and area IDs
        shank_sample_areas = gui_data.av(shank_sample_idx_ccf);

        shank_sample_areas_brainidx = find(shank_sample_areas ~= 1);
        shank_sample_area_boundaries = ...
            [1;find(diff(double(shank_sample_areas(shank_sample_areas_brainidx)))~=0)+1; ...
            length(shank_sample_areas_brainidx)];
        shank_area_idx = shank_sample_areas(shank_sample_areas_brainidx(shank_sample_area_boundaries(1:end-1)));

        % Get distance from tip for each sample coordinate
        % (signed distance: towards tip +, away from tip -)
        stored_sample_idx = coord_inbounds(shank_sample_areas_brainidx(shank_sample_area_boundaries));
        shank_tip_distance = vecnorm((shank_vector(2,:) - ...
            shank_sample_coords_bregma(stored_sample_idx,:))')';
        shank_direction = sign(norm(diff(shank_vector,[],1)) - ...
            (vecnorm((shank_vector(1,:) - ...
            shank_sample_coords_bregma(stored_sample_idx,:))')'));

        shank_tip_distance_signed = shank_tip_distance.*shank_direction;

        % Store probe areas and boundaries (in distance from tip)
        curr_shank_areas = gui_data.st(shank_area_idx,:);
        curr_shank_areas.tip_distance = ...
            [shank_tip_distance_signed(1:end-1), ...
            shank_tip_distance_signed(2:end)];
        curr_shank_areas.probe_shank(:) = curr_shank;
        shank_areas{curr_shank} = curr_shank_areas;

    end

    probe_areas{curr_probe} = vertcat(shank_areas{:});

end

% Get probe properties
probe_angles_cat = horzcat(gui_data.probe.angle);
probe_properties = struct( ...
    'probe_type',{gui_data.probe.type}, ...
    'rotation_angle',num2cell(probe_angles_cat(3,:)));

% Prompt user for save filename if not entered
if nargin == 3 || isempty(save_filename)
    [save_file,save_path] = uiputfile('probe_positions.mat','Save probe positions as...');
    save_filename = fullfile(save_path,save_file);
end
if ~exist(fileparts(save_filename),'dir')
    mkdir(fileparts(save_filename));
end

save(save_filename,'probe_positions_ccf','probe_areas','probe_properties');

end

function load_probe_positions(h,eventdata,probe_atlas_gui)

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Choose file and load
[probe_file,probe_path] = uigetfile('probe_positions.mat','Choose probe positions to load...');
probe_filename = fullfile(probe_path,probe_file);
load(probe_filename);

% Remove any pre-existing probes
if isfield(gui_data,'probe') && ~isempty(gui_data.probe)
    extant_n_probes = length(gui_data.probe);
    for i = 1:extant_n_probes
        probe_remove([],[],probe_atlas_gui);
        gui_data = guidata(probe_atlas_gui);
    end
end

% Create and position each saved probe
for curr_probe = 1:length(probe_positions_ccf)

    % Create probe
    % (use stored probe type, or guess from shank number if not)
    if exist('probe_properties','var')
        probe_type = probe_properties(curr_probe).probe_type;
    else
        switch size(probe_positions_ccf{curr_probe},3)
            case 1
                probe_type = 'Neuropixels 1.0';
            case 4
                probe_type = 'Neuropixels 2.0';
        end
    end
    probe_add([],[],probe_atlas_gui,probe_type);
    gui_data = guidata(probe_atlas_gui);

    % Convert saved probe coordinates CCF to stereotaxic
    % (CCF [AP,DV,ML], re-order for transform to [ML,AP,DV]
    curr_probe_positions_bregma =  ...
        reshape(ccf2bregma(gui_data, ...
        reshape(probe_positions_ccf{curr_probe}([3,1,2],:),3,[])')', ...
        size(probe_positions_ccf{curr_probe}));

    % Move probe trajectory to align with probe
    ref_shank = gui_data.probe(curr_probe).ref_shank;

    dv_lim = zlim(gui_data.handles.axes_atlas);
    trajectory_endpoints = ...
        interp1(curr_probe_positions_bregma(3,:,ref_shank), ...
        curr_probe_positions_bregma(:,:,ref_shank)',dv_lim,'linear','extrap');

    [gui_data.probe(curr_probe).trajectory.XData, ...
        gui_data.probe(curr_probe).trajectory.YData, ...
        gui_data.probe(curr_probe).trajectory.ZData] = deal( ...
        trajectory_endpoints(:,1), ...
        trajectory_endpoints(:,2), ...
        trajectory_endpoints(:,3));

    % Set probe DV coordinate
    gui_data.probe(curr_probe).dv = curr_probe_positions_bregma(3,2,1);

    % Set probe rotation angle (if stored)
    if exist('probe_properties','var')
        gui_data.probe(curr_probe).angle(3) = ...
            probe_properties(curr_probe).rotation_angle;
    end

    % Update guidata
    guidata(probe_atlas_gui,gui_data);

    % Update probe position and coordinates
    update_probe_position(probe_atlas_gui);
    update_probe_areas_coordinates(probe_atlas_gui);

end

% Update slice
update_slice(probe_atlas_gui);

end


%% Manipulator interfacing

function connect_newscale(h,eventdata,probe_atlas_gui)

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Flip checked status
switch h.Checked; case 'on'; new_check = 'off'; case 'off'; new_check = 'on'; end;
h.Checked = new_check;

switch new_check
    case 'on'
        % Create button: zero probe at brain surface
        button_fontsize = 12;
        button_position = [0.70,0,0.20,0.05];
        gui_data.handles.zero_dv_button = ...
            uicontrol('Parent',probe_atlas_gui,'Style','pushbutton','FontSize',button_fontsize, ...
            'Units','normalized','Position',button_position,'String','Set probe at brain surface', ...
            'Callback',{@set_manipulator_dv_offset,probe_atlas_gui});
        guidata(probe_atlas_gui, gui_data);

        % Add "connecting" message
        set(gui_data.probe_coordinates_text,'String','CONNECTING TO NEW SCALE MPM...');
        set(gui_data.probe_coordinates_text,'Color','r')

        % Initialize MPM client
        if ~isdeployed
            % (being run in matlab: dll is kept in helpers folder)
            newscale_client_filename = fullfile( ...
                fileparts(which('neuropixels_trajectory_explorer')), ...
                'nte_helpers','newscale','NstMpmClientAccess.dll');
        elseif isdeployed
            % (standalone: included in exe, load)
            newscale_client_filename = which('NstMpmClientAccess.dll');
        end

        NET.addAssembly(newscale_client_filename);
        import NstMpmClientAccess.*
        newscale_client = NstMpmClientAccess.NstMpmClient;

        % Get IP and port configuration
        % (load settings: default is same computer, port 8080)
        matlab_settings = settings;
        if ~hasGroup(matlab_settings,'neuropixels_trajectory_explorer')
            addGroup(matlab_settings,'neuropixels_trajectory_explorer');
        end
        if ~hasSetting(matlab_settings.neuropixels_trajectory_explorer,'newscale_ip')
            addSetting(matlab_settings.neuropixels_trajectory_explorer,'newscale_ip');
            addSetting(matlab_settings.neuropixels_trajectory_explorer,'newscale_port');

            matlab_settings.neuropixels_trajectory_explorer.newscale_ip.PersonalValue = 'localhost';
            matlab_settings.neuropixels_trajectory_explorer.newscale_port.PersonalValue = '8080';
        end

        newscale_client_settings = inputdlg({'IP address (localhost if this computer):', ...
            'Port (Pathfinder: Coordinate Sys > ... > Http server) :'},'Pathfinder',1, ...
            {matlab_settings.neuropixels_trajectory_explorer.newscale_ip.ActiveValue, ...
            matlab_settings.neuropixels_trajectory_explorer.newscale_port.ActiveValue});
        newscale_client.IP_Address = newscale_client_settings{1};
        newscale_client.Port = str2num(newscale_client_settings{2});

        % Save current settings for future sessions
        matlab_settings.neuropixels_trajectory_explorer.newscale_ip.PersonalValue = char(newscale_client.IP_Address);
        matlab_settings.neuropixels_trajectory_explorer.newscale_port.PersonalValue = num2str(newscale_client.Port);

        % Initial MPM query
        newscale_client.QueryMpmApplication;

        % (if there was a query problem, error out)
        if any(newscale_client.LastError ~= '')
            error('Error querying MPM: %s',newscale_client.LastError);
        end

        % Remove any pre-existing probes
        if isfield(gui_data,'probe') && ~isempty(gui_data.probe)
            user_n_probes = length(gui_data.probe);
            for i = 1:user_n_probes
                probe_remove([],[],probe_atlas_gui);
                gui_data = guidata(probe_atlas_gui);
            end
        end

        % Add number of MPM-connected probes
        newscale_n_probes = newscale_client.AppData.Probes;
        for i = 1:newscale_n_probes
            newscale_probe_info = newscale_client.AppData.GetProbe(i-1);
            switch newscale_probe_info.ShankCount
                case 1
                    probe_type = 'Neuropixels 1.0';
                case 4
                    probe_type = 'Neuropixels 2.0';
            end
            probe_add([],[],probe_atlas_gui,probe_type);
            gui_data = guidata(probe_atlas_gui);
        end

        % Set manipulator DV offset for brain surface
        gui_data.manipulator_dv_offset = zeros(newscale_n_probes,1);

        % Save newscale_client in guidata
        gui_data.connection.manipulator.model = 'New Scale MPM';
        gui_data.connection.manipulator.client = newscale_client;
        guidata(probe_atlas_gui, gui_data);

        % Set up timer function for updating probe position
        manipulator_query_rate = 5; % Queries per second (hard-coding, 10Hz is ~max)
        gui_data.connection.manipulator.timer_fcn = timer('TimerFcn', ...
            {@get_newscale_position,probe_atlas_gui}, ...
            'Period', 1/manipulator_query_rate, 'ExecutionMode','fixedSpacing', ...
            'TasksToExecute', inf);

        % Restore text color
        set(gui_data.probe_coordinates_text,'Color','k')

        % Store timer function and start
        % (necessary for the standalone, which deletes function on 'start')
        guidata(probe_atlas_gui,gui_data);
        start(gui_data.connection.manipulator.timer_fcn)

    case 'off'
        % Stop timer function and delete connection
        try
            stop(gui_data.connection.manipulator.timer_fcn)
        catch
        end
        gui_data.connection = rmfield(gui_data.connection,'manipulator');

        % Remove manipulator buttons
        delete(gui_data.handles.zero_dv_button);

        % Update gui data
        guidata(probe_atlas_gui,gui_data);

        % Update probe coordinates
        update_probe_areas_coordinates(probe_atlas_gui);
end

end

function get_newscale_position(obj,event,probe_atlas_gui)

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Query MPM app for probe information
gui_data.connection.manipulator.client.QueryMpmApplication;

% Loop through all MPM probes, update data
for curr_newscale_probe = 1:gui_data.connection.manipulator.client.AppData.Probes

    % Get given MPM probe data (0-indexed)
    newscale_probe_info = gui_data.connection.manipulator.client.AppData.GetProbe(curr_newscale_probe-1);

    % Get tip position of probe (MPM convention: -Z is down)
    mpm_tip = [newscale_probe_info.Tip_X_ML; newscale_probe_info.Tip_Y_AP; -newscale_probe_info.Tip_Z_DV];

    % Check if any changes to probe (if not, skip)
    curr_probe_position = cell2mat(get(gui_data.probe(curr_newscale_probe).line, ...
        {'XData','YData','ZData'})');
    if all(mpm_tip == curr_probe_position(:,2))
        continue
    end

    % Calculate top position of the probe (back up from bottom by angles)

    % (MPM convention: Polar is relative to Posterior Angle, Pitch: 0 is vertical)
    mpm2nte_angles = ...
        [newscale_probe_info.Polar-double(gui_data.connection.manipulator.client.AppData.PosteriorAngle); ...
        90-newscale_probe_info.Pitch; ...
        newscale_probe_info.ShankOrientation];

    % Get DV offset relative to zeroing at brain surface (if applicable)
    if isfield(gui_data,'manipulator_dv_offset') && ...
            length(gui_data.manipulator_dv_offset) >= curr_newscale_probe
        manipulator_dv_offset = gui_data.manipulator_dv_offset(curr_newscale_probe);
    else
        manipulator_dv_offset = 0;
    end
    mpm_tip_dv_adjusted = mpm_tip + [0;0;manipulator_dv_offset];

    % Update DV and angles
    gui_data.probe(curr_newscale_probe).dv = mpm_tip_dv_adjusted(3);
    gui_data.probe(curr_newscale_probe).angle = mpm2nte_angles;

    % Update the probe and trajectory reference
    ml_lim = xlim(gui_data.handles.axes_atlas);
    ap_lim = ylim(gui_data.handles.axes_atlas);
    dv_lim = zlim(gui_data.handles.axes_atlas);
    max_ref_length = norm([range(ap_lim);range(dv_lim);range(ml_lim)]);
    [x,y,z] = sph2cart( ...
        deg2rad(90-mpm2nte_angles(1)),  ...
        deg2rad(180+mpm2nte_angles(2)), ...
        -max_ref_length);

    % Move trajectory (draw line through point and DV 0 with max length)
    trajectory_top_ap = interp1(mpm_tip_dv_adjusted(3)+[0,z],mpm_tip(2)+[0,y],0,'linear','extrap');
    trajectory_top_ml = interp1(mpm_tip(3)+[0,z],mpm_tip_dv_adjusted(1)+[0,x],0,'linear','extrap');

    trajectory_top = [trajectory_top_ml,trajectory_top_ap,0];
    trajectory_bottom = trajectory_top + [x,y,z];

    trajectory_vector = [trajectory_top;trajectory_bottom]';

    set(gui_data.probe(curr_newscale_probe).trajectory, ...
        'XData',trajectory_vector(1,:), ...
        'YData',trajectory_vector(2,:), ...
        'ZData',trajectory_vector(3,:));

    % Update gui data
    guidata(probe_atlas_gui, gui_data);

    % Get bregma-lambda distance (from Probe A), re-scale atlas if changed
    newscale_probe_info = gui_data.connection.manipulator.client.AppData.GetProbe(0);
    newscale_bregma_lambda_distance = ...
        norm([newscale_probe_info.Bregma_X,newscale_probe_info.Bregma_Y,newscale_probe_info.Bregma_Z]- ...
        [newscale_probe_info.Lambda_X,newscale_probe_info.Lambda_Y,newscale_probe_info.Lambda_Z]);
    if newscale_bregma_lambda_distance ~= gui_data.bregma_lambda_distance_curr
        update_brain_scale(probe_atlas_gui,newscale_bregma_lambda_distance);
    end

    % Select current probe and update position
    select_probe(gui_data.probe(curr_newscale_probe).line,[],probe_atlas_gui)
    update_probe_position(probe_atlas_gui);

end

% Select MPM-selected probe (0-indexed, unselected = -1 so force >1)
newscale_selected_probe = max(gui_data.connection.manipulator.client.AppData.SelectedProbe+1,1);
select_probe(gui_data.probe(newscale_selected_probe).line,[],probe_atlas_gui)

% Update slice and position for selected probe
update_probe_areas_coordinates(probe_atlas_gui);
update_slice(probe_atlas_gui);

end

function set_manipulator_dv_offset(h,eventdata,probe_atlas_gui)
% Set probe tip DV at brain surface, apply DV offset

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Get probe position
probe_position = ...
    [gui_data.probe(gui_data.selected_probe).line.XData; ...
    gui_data.probe(gui_data.selected_probe).line.YData; ...
    gui_data.probe(gui_data.selected_probe).line.ZData];
probe_tip = probe_position(:,2);

% Get brain surface at ML/AP position
% (use brain outline mesh: find closest surface coordinate)
brain_outline_median_dv = median(gui_data.handles.brain_outline.Vertices(:,3));
use_vertices = find(gui_data.handles.brain_outline.Vertices(:,3) <= brain_outline_median_dv);

[~,mesh_coord_idx] = min(pdist2(probe_tip(1:2)', ...
    gui_data.handles.brain_outline.Vertices(use_vertices,1:2)));
manipulator_dv_offset = ...
    gui_data.handles.brain_outline.Vertices(use_vertices(mesh_coord_idx),3) - probe_tip(3);

% Store DV offset for currently selected probe
% (combine with current offset, if there is one)
manipulator_dv_offset_total = ...
    manipulator_dv_offset + gui_data.manipulator_dv_offset(gui_data.selected_probe);

gui_data.manipulator_dv_offset(gui_data.selected_probe) = manipulator_dv_offset_total;

% Update gui data
guidata(probe_atlas_gui, gui_data);

end

function connect_scientifica(h,eventdata,probe_atlas_gui)

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Flip checked status
switch h.Checked; case 'on'; new_check = 'off'; case 'off'; new_check = 'on'; end;
h.Checked = new_check;

switch new_check
    case 'on'
        % Create button: zero manipulator
        button_fontsize = 12;
        button_position = [0.75,0,0.15,0.05];
        gui_data.handles.zero_manipulator_button = ...
            uicontrol('Parent',probe_atlas_gui,'Style','pushbutton','FontSize',button_fontsize, ...
            'Units','normalized','Position',button_position,'String','Zero manipulator', ...
            'Callback',{@zero_scientifica,probe_atlas_gui});

        % Update gui data
        guidata(probe_atlas_gui, gui_data);

        % Add "connecting" message
        set(gui_data.probe_coordinates_text,'String','CONNECTING TO SCIENTIFICA PATCHSTAR...');
        set(gui_data.probe_coordinates_text,'Color','r')

        % Find serial ports and prompt choice
        serial_ports = serialportlist('available');
        scientifica_serial_port = serial_ports(listdlg( ...
            'ListString',serial_ports,'SelectionMode','single'));

        % Connect to the manipulator, configure, store
        scientifica_connection = serialport(scientifica_serial_port,9600); % Motion Card 1: baud rate = 9600
        configureTerminator(scientifica_connection,'CR'); % Terminator = carriage return
        writeline(scientifica_connection,'ANGLE A'); % Set auto angle
        readline(scientifica_connection); % Read feedback
        writeline(scientifica_connection,'ZERO'); % Zero manipulator
        readline(scientifica_connection); % Read feedback

        gui_data.connection.manipulator.model = 'Scientifica Patchstar';
        gui_data.connection.manipulator.client = scientifica_connection;

        % Set up timer function for updating probe position
        manipulator_query_rate = 5; % MPM queries per second (hard-coding, 10Hz is ~max)
        gui_data.connection.manipulator.timer_fcn = timer('TimerFcn', ...
            {@get_scientifica_position,probe_atlas_gui}, ...
            'Period', 1/manipulator_query_rate, 'ExecutionMode','fixedSpacing', ...
            'TasksToExecute', inf);

        % Restore text color
        set(gui_data.probe_coordinates_text,'Color','k')

        % Store timer function and start
        % (necessary for the standalone, which deletes function on 'start')
        guidata(probe_atlas_gui,gui_data);
        start(gui_data.connection.manipulator.timer_fcn)

    case 'off'
        % Stop and delete timer function
        try
            stop(gui_data.connection.manipulator.timer_fcn)
        catch
        end
        delete(gui_data.connection.manipulator.timer_fcn)

        % Delete serial connection
        delete(gui_data.connection.manipulator.client)
        % Remove manipulator buttons
        delete(gui_data.handles.zero_manipulator_button);
end

end

function get_scientifica_position(obj,event,probe_atlas_gui)

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Clear the manipulator buffer
flush(gui_data.connection.manipulator.client)

% Get position
% (allow a few attempts, if conflics with other commands)
writeline(gui_data.connection.manipulator.client,'P');
scientifica_position = str2num(readline(gui_data.connection.manipulator.client));

writeline(gui_data.connection.manipulator.client,'ANGLE');
scientifica_elevation_angle = str2num(readline(gui_data.connection.manipulator.client));
% (convert coordinate order and direction)
probe_tip = (scientifica_position([2,1,3]).*[1,-1,-1])'/10000; % reports as 1/10 microns
probe_angle = [90,scientifica_elevation_angle,0]; % TO DO: currently assume 90 azimuth and no rotation

% (using length of recording sites, not full length of the probe from VCS)
[x,y,z] = sph2cart( ...
    deg2rad(90-probe_angle(1)),  ...
    deg2rad(180+probe_angle(2)), ...
    gui_data.probe.length);
probe_top = probe_tip + [x; y; z];

% Set probe vector
probe_vector = [probe_top, probe_tip];

% Update angles
gui_data.probe(1).angle = probe_angle;

% Change probe location
set(gui_data.probe(1).line, ...
    'XData',probe_vector(1,:), ...
    'YData',probe_vector(2,:), ...
    'ZData',probe_vector(3,:));

% Update the probe and trajectory reference
ml_lim = xlim(gui_data.handles.axes_atlas);
ap_lim = ylim(gui_data.handles.axes_atlas);
dv_lim = zlim(gui_data.handles.axes_atlas);
max_ref_length = norm([range(ap_lim);range(dv_lim);range(ml_lim)]);
[x,y,z] = sph2cart( ...
    deg2rad(90-probe_angle(1)),  ...
    deg2rad(180+probe_angle(2)), ...
    -max_ref_length);

% Move probe reference (draw line through point and DV 0 with max length)
probe_ref_top_ap = interp1(probe_vector(3,2)+[0,z],probe_vector(2,2)+[0,y],0,'linear','extrap');
probe_ref_top_ml = interp1(probe_vector(3,2)+[0,z],probe_vector(1,2)+[0,x],0,'linear','extrap');

probe_ref_top = [probe_ref_top_ml,probe_ref_top_ap,0];
probe_ref_bottom = probe_ref_top + [x,y,z];

trajectory_vector = [probe_ref_top;probe_ref_bottom]';

set(gui_data.probe(1).trajectory(1), ...
    'XData',trajectory_vector(1,:), ...
    'YData',trajectory_vector(2,:), ...
    'ZData',trajectory_vector(3,:));

% Update gui data
guidata(probe_atlas_gui, gui_data);

% Update the slice and probe coordinates
update_probe_areas_coordinates(probe_atlas_gui);

% Update slice
update_slice(probe_atlas_gui);

end

function zero_scientifica(h,eventdata,probe_atlas_gui)
% Set probe tip DV at brain surface, apply DV offset

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Stop manipulator read timer
stop(gui_data.connection.manipulator.timer_fcn);

% Zero manipulator
writeline(gui_data.connection.manipulator.client,'ZERO'); % Zero manipulator
readline(gui_data.connection.manipulator.client); % Read feedback

% Re-start manipulator read timer
start(gui_data.connection.manipulator.timer_fcn);

end

%% Recording interfacing

function connect_openephys(h,eventdata,probe_atlas_gui)

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Flip checked status
switch h.Checked; case 'on'; new_check = 'off'; case 'off'; new_check = 'on'; end;
h.Checked = new_check;

switch new_check
    case 'on'

        % Get IP and port configuration
        % (load settings: default is same computer)
        matlab_settings = settings;
        if ~hasGroup(matlab_settings,'neuropixels_trajectory_explorer')
            addGroup(matlab_settings,'neuropixels_trajectory_explorer');
        end
        if ~hasSetting(matlab_settings.neuropixels_trajectory_explorer,'openephys_ip')
            addSetting(matlab_settings.neuropixels_trajectory_explorer,'openephys_ip');
            matlab_settings.neuropixels_trajectory_explorer.openephys_ip.PersonalValue = 'localhost';
        end

        openephys_ip = inputdlg({'IP address (''localhost'' if this computer):'}, ...
            'Open Ephys',1,{matlab_settings.neuropixels_trajectory_explorer.openephys_ip.ActiveValue});
        openephys_port = 37497; % (this is constant in Open Ephys)

        % Save current settings for future sessions
        matlab_settings.neuropixels_trajectory_explorer.openephys_ip.PersonalValue = char(openephys_ip);

        % Confirm open ephys is open on that IP (port always 37497)
        try
            openephys_status = webread(sprintf('http://%s:%d/api/status', ...
                openephys_ip{1},openephys_port));
        catch me
            errordlg(sprintf('Open Ephys not accessible on %s:%d', ...
                openephys_ip{1},openephys_port),'Open Ephys');
        end

        % Set IP/port for recording software
        gui_data.connection.recording.software = 'Open Ephys';
        gui_data.connection.recording.ip = openephys_ip{1};
        gui_data.connection.recording.port = openephys_port;

    case 'off'
        % Remove recording connection
        if isfield(gui_data.connection,'recording')
            gui_data.connection = rmfield(gui_data.connection,'recording');
        end

end

% Update gui data
guidata(probe_atlas_gui, gui_data);

% Send probe coordinates
update_probe_areas_coordinates(probe_atlas_gui);

end

function connect_spikeglx(h,eventdata,probe_atlas_gui)

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Flip checked status
switch h.Checked; case 'on'; new_check = 'off'; case 'off'; new_check = 'on'; end;
h.Checked = new_check;

switch new_check
    case 'on'

        % Get IP and port configuration
        % (load settings: default is same computer)
        matlab_settings = settings;
        if ~hasGroup(matlab_settings,'neuropixels_trajectory_explorer')
            addGroup(matlab_settings,'neuropixels_trajectory_explorer');
        end
        if ~hasSetting(matlab_settings.neuropixels_trajectory_explorer,'spikeglx_ip')
            addSetting(matlab_settings.neuropixels_trajectory_explorer,'spikeglx_ip');
            addSetting(matlab_settings.neuropixels_trajectory_explorer,'spikeglx_port');

            matlab_settings.neuropixels_trajectory_explorer.spikeglx_ip.PersonalValue = '127.0.0.1';
            matlab_settings.neuropixels_trajectory_explorer.spikeglx_port.PersonalValue = '4142';
        end

        spikeglx_settings = inputdlg({'IP address:','Port:'}, ...
            'SpikeGLX',1,{matlab_settings.neuropixels_trajectory_explorer.spikeglx_ip.ActiveValue, ...
            matlab_settings.neuropixels_trajectory_explorer.spikeglx_port.ActiveValue});

        spikeglx_ip = spikeglx_settings{1};
        spikeglx_port = str2num(spikeglx_settings{2});

        % Save current settings for future sessions
        matlab_settings.neuropixels_trajectory_explorer.spikeglx_ip.PersonalValue = spikeglx_settings{1};
        matlab_settings.neuropixels_trajectory_explorer.spikeglx_port.PersonalValue = spikeglx_settings{2};

        % Connect to SpikeGLX
        try
            spikeglx_client = SpikeGL(spikeglx_ip,spikeglx_port);

            % Set IP/port for recording software
            gui_data.connection.recording.software = 'SpikeGLX';
            gui_data.connection.recording.client = spikeglx_client;

        catch me
            errordlg({sprintf('SpikeGLX not accessible on %s:%d',spikeglx_ip,spikeglx_port), ...
                'Ensure SpikeGLX server is running (SpikeGLX console: Options >  Command Server Settings > Enable)'},'SpikeGLX');
        end

    case 'off'
        % Remove recording connection
        if isfield(gui_data.connection,'recording')
            gui_data.connection = rmfield(gui_data.connection,'recording');
        end

end

% Update gui data
guidata(probe_atlas_gui, gui_data);

% Send probe coordinates
update_probe_areas_coordinates(probe_atlas_gui);

end

function send_recording_areas(gui_data,probe_depth,area_boundaries,area_labels,area_hexcolors)

switch gui_data.connection.recording.software

    case 'Open Ephys'
        % Open Ephys area conventions:
        % <probe_name>;<start_index_1>-<end_index_1>,<region_ID_1>,<hex_color_1>;<start_index_2>-<end_index_2>,...;
        %
        % Example:
        % ProbeA;0-69,PT,FF909F;70-97,PVT,FF909F;98-161,-,000000;162-173,-,000000,174-185,SF,90CBED;...
        %
        % The "start_index" / "end_index" are in the indices of the electrodes in a
        % given region, ideally going all the way up the probe. The Probe Viewer
        % will then display a subset depending on which electrodes are selected.

        %%% NOTE: not sure how to send multi-shank at the moment, just send
        %%% the first shank's info: 
        use_shank = 1;
        area_boundaries = area_boundaries{use_shank};
        area_labels = area_labels{use_shank};
        area_hexcolors = area_hexcolors{use_shank};

        % Calculate the depths of each site along the trajectory
        n_sites = 960;
        site_y_spacing = 0.02;
        probe_sites = reshape(repmat(((1:n_sites/2)-1)*site_y_spacing,2,1),[],1);
        probe_sites_depth = sort(probe_depth - probe_sites);
        probe_sites_depth_bins = [probe_sites_depth - site_y_spacing/2; ...
            probe_sites_depth(end) + site_y_spacing/2];

        % Get the area boundaries as site numbers (flip top/tip)
        area_boundaries_sites = discretize(area_boundaries,probe_sites_depth_bins,(n_sites:-1:1)-1);

        % Convert selected probe number to letter
        alphabet = 'A':'Z';
        probe_letter = alphabet(gui_data.probe(gui_data.selected_probe).recording_slot);

        send_areas = find(~isnan(area_boundaries_sites));
        [~,send_area_sort] = sort(area_boundaries_sites(send_areas));
        areas_send_txt = [sprintf('Probe%s;',probe_letter), ...
            cell2mat(arrayfun(@(x) sprintf('%d-%d,%s,%s;', ...
            area_boundaries_sites(x+1),area_boundaries_sites(x), ...
            area_labels{x}, ...
            area_hexcolors{x}),send_areas(send_area_sort),'uni',false)')];

        % Get probe viewer processor number
        openephys_processors = webread(sprintf('http://%s:%d/api/processors', ...
            gui_data.connection.recording.ip,gui_data.connection.recording.port));
        probe_viewer_idx = strcmp({openephys_processors.processors.name},'Probe Viewer');

        % Send areas to Open Ephys
        if any(probe_viewer_idx)
            openephys_url = sprintf('http://%s:%d/api/processors/%d/config', ...
                gui_data.connection.recording.ip, ...
                gui_data.connection.recording.port, ...
                openephys_processors.processors(probe_viewer_idx).id);
            openephys_send_status = webwrite(openephys_url, struct('text',areas_send_txt), ...
                weboptions('RequestMethod','put','MediaType','application/json'));
        end

    case 'SpikeGLX'
        % SpikeGLX area conventions:
        %     Set anatomy data string with Pinpoint format:
        %     [probe-id,shank-id](startpos,endpos,R,G,B,rgnname)(startpos,endpos,R,G,B,rgnname)…()
        %        - probe-id: SpikeGLX logical probe id.
        %        - shank-id: [0..n-shanks].
        %        - startpos: region start in microns from tip.
        %        - endpos:   region end in microns from tip.
        %        - R,G,B:    region color as RGB, each [0..255].
        %        - rgnname:  region name text.

        % Get SpikeGLX probes (unused at the moment)
        orig_warning = warning;
        warning('off','all')
        spikeglx_probelist = GetProbeList(gui_data.connection.recording.client);
        spike_glx_probelist_parsed = regexp(spikeglx_probelist, ...
            '(\d*),(\d*),PRB_(\d*)_(\d*)_(\d*)_(\d*)','tokens');
        warning(orig_warning);

        % If selected probe index is more than number of SpikeGLX: do nothing
        if gui_data.selected_probe > length(spikeglx_probelist)
            return
        end

        % Get area depths relative to probe tip
        % (SpikeGLX is microns from tip, so add in tip length)
        tip_length = 175;
        area_boundaries_um = cellfun(@(bounds) -(bounds-probe_depth)*1000 + ...
            tip_length,area_boundaries,'uni',false);

        % Colors: hex to RGB
        area_rgbcolors = cellfun(@(hex) cell2mat(cellfun(@(x) ...
            hex2dec({x(1:2),x(3:4),x(5:6)})', ...
            hex,'uni',false)),area_hexcolors,'uni',false);

        % (note: SpikeGLX zero indexes probe/shank)
        areas_send_txt = arrayfun(@(shank) [sprintf('[%d,%d]', ...
            gui_data.probe(gui_data.selected_probe).recording_slot-1,shank-1), ...
            cell2mat(arrayfun(@(x) sprintf('(%d,%d,%g,%g,%g,%s)', ...
            area_boundaries_um{shank}(x+1),area_boundaries_um{shank}(x)-1, ...
            area_rgbcolors{shank}(x,:), area_labels{shank}{x}), ...
            (1:length(area_boundaries_um{shank})-1)','uni',false)')], ...
            1:length(area_boundaries),'uni',false);

        % Send areas to SpikeGLX
        % (sends warning about connection: turn warnings off/on to avoid)
        orig_warning = warning;
        warning('off','all')
        cellfun(@(txt) SetAnatomy_Pinpoint(gui_data.connection.recording.client,txt),areas_send_txt);
        warning(orig_warning);

        % SpikeGLX TO DO:
        % Get geometry of recorded sites by:
        % x = GetGeomMap(gui_data.connection.recording.client,ip)
        % (ip = probe index, zero-indexed)
        % (commands often take js = jth stream (0=NI, 1=Onebox,2=imec probe)
        % (ip is the ith object of the stream, the ith probe)
        % (need to execute this one level back where it's pulling the areas)

end

end



%% General functions

function draw_brain(probe_atlas_gui)

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Draw brain outline
slice_spacing = 5;
if ~isdeployed
    % (being run in matlab: can use bwmorph3)
    brain_volume = ...
        bwmorph3(bwmorph3(gui_data.av(1:slice_spacing:end, ...
        1:slice_spacing:end,1:slice_spacing:end)>1,'majority'),'majority');
elseif isdeployed
    % (standalone mode: can't use bwmorph3, slightly messier volume)
    brain_volume = ...
        gui_data.av(1:slice_spacing:end, ...
        1:slice_spacing:end,1:slice_spacing:end)>1;
end

[ap_grid_ccf,dv_grid_ccf,ml_grid_ccf] = ...
    ndgrid(1:slice_spacing:size(gui_data.av,1), ...
    1:slice_spacing:size(gui_data.av,2), ...
    1:slice_spacing:size(gui_data.av,3));

[ml_grid_bregma,ap_grid_bregma,dv_grid_bregma] = ...
    ccf2bregma(gui_data,ml_grid_ccf,ap_grid_ccf,dv_grid_ccf);

brain_outline_patchdata = isosurface(ml_grid_bregma,ap_grid_bregma, ...
    dv_grid_bregma,brain_volume,0.5);

if ~isfield(gui_data.handles,'brain_outline')
    % If a brain outline doesn't exist yet, draw it
    brain_outline = patch( ...
        gui_data.handles.axes_atlas, ...
        'Vertices',brain_outline_patchdata.vertices, ...
        'Faces',brain_outline_patchdata.faces, ...
        'FaceColor',[0.5,0.5,0.5],'EdgeColor','none','FaceAlpha',0.1, ...
        'PickableParts','none'); % make unclickable, since probes are inside and clickable

    gui_data.handles.brain_outline = brain_outline;
else
    % If a brain outline exists, set new faces/vertices
    set(gui_data.handles.brain_outline, ...
        'Vertices',brain_outline_patchdata.vertices, ...
        'Faces',brain_outline_patchdata.faces);
end

% Set the axes bounds to contain the whole brain
xlim(gui_data.handles.axes_atlas,[min(ml_grid_bregma(:)),max(ml_grid_bregma(:))]);
ylim(gui_data.handles.axes_atlas,[min(ap_grid_bregma(:)),max(ap_grid_bregma(:))]);
zlim(gui_data.handles.axes_atlas,[min(dv_grid_bregma(:)),max(dv_grid_bregma(:))]);

% Update gui data
guidata(probe_atlas_gui, gui_data);

end

function select_probe(h,eventdata,probe_atlas_gui)
% Select active/controllable probe

% Get guidata
gui_data = guidata(probe_atlas_gui);

% Get index of clicked probe
selected_probe_idx = cellfun(@(x) any(ismember(h,x)),{gui_data.probe.line});

% Color probe/axes by selected/unselected
selected_color = [0,0,1];
unselected_color = [0,0,0];
set(vertcat(gui_data.probe.line),'color',unselected_color);
set(gui_data.probe(selected_probe_idx).line,'color',selected_color);

% Set selected probe
gui_data.selected_probe = find(selected_probe_idx);

% Update gui data
guidata(probe_atlas_gui, gui_data);

% Update the slice and probe coordinates
update_probe_areas_coordinates(probe_atlas_gui);
update_slice(probe_atlas_gui);

end

function flag = rotate_clickable(obj,event_obj)
% If the object tag is 'rotate_clickable', then enable clicking even during
% rotate3d
if strcmpi(obj.Tag,'rotate_clickable')
    flag = true;
else
    flag = false;
end
end


function read_incoming(source,eventdata,probe_atlas_gui)
% Read incoming messages from TCP clients

incoming_message = jsondecode(readline(source));

% Save command
if strcmp(incoming_message.message,'save')
    save_probe_positions([],[],probe_atlas_gui,incoming_message.save_filename)
end

end



%% Load and format structure tree
% (copied wholesale from cortex-lab/allenCCF/Browsing Functions/loadStructureTree to remove
% dependence)

function structureTreeTable = load_structure_tree(fn)

if nargin<1
    p = mfilename('fullpath');
    fn = fullfile(fileparts(fileparts(p)), 'structure_tree_safe_2017.csv');
end

[~, fnBase] = fileparts(fn);
if ~isempty(strfind(fnBase, '2017'))
    mode = '2017';
else
    mode = 'old';
end

fid = fopen(fn, 'r');

if strcmp(mode, 'old')
    titles = textscan(fid, '%s%s%s%s%s%s%s%s%s%s%s%s%s%s%s%s%s%s%s%s%s', 1, 'delimiter', ',');
    titles = cellfun(@(x)x{1}, titles, 'uni', false);
    titles{1} = 'index'; % this is blank in the file

    data = textscan(fid, '%d%s%d%s%d%s%d%d%d%d%d%s%s%d%d%s%d%s%s%d%d', 'delimiter', ',');

elseif strcmp(mode, '2017')
    titles = textscan(fid, repmat('%s', 1, 21), 1, 'delimiter', ',');
    titles = cellfun(@(x)x{1}, titles, 'uni', false);

    data = textscan(fid, ['%d%d%s%s'... % 'id'    'atlas_id'    'name'    'acronym'
        '%s%d%d%d'... % 'st_level'    'ontology_id'    'hemisphere_id'    'weight'
        '%d%d%d%d'... % 'parent_structure_id'    'depth'    'graph_id'     'graph_order'
        '%s%s%d%s'... % 'structure_id_path'    'color_hex_triplet' neuro_name_structure_id neuro_name_structure_id_path
        '%s%d%d%d'... % 'failed'    'sphinx_id' structure_name_facet failed_facet
        '%s'], 'delimiter', ','); % safe_name

    titles = ['index' titles];
    data = [[0:numel(data{1})-1]' data];

end


structureTreeTable = table(data{:}, 'VariableNames', titles);

fclose(fid);

end

%% Hierarchy select dialog box
% (copied wholesale from cortex-lab/allenCCF/Browsing Functions/hierarchicalSelect to remove dependence)

function selIdx = hierarchical_select(st)

selID = 567; % Cerebrum, default to start

[boxList, idList] = makeBoxList(st, selID);

ud.idList = idList; ud.st = st;

% make figure
f = figure; set(f, 'KeyPressFcn', @hierarchical_select_ok);

% selector box
ud.hBox = uicontrol(f, 'Style', 'listbox', 'String', boxList, ...
    'Callback', @hierarchical_select_update, 'Value', find(idList==selID),...
    'Units', 'normalized', 'Position', [0.1 0.2 0.8 0.7],...
    'KeyPressFcn', @hierarchical_select_ok);

titleStr = boxList{idList==selID}; titleStr = titleStr(find(titleStr~=' ', 1):end);
ud.hSelTitle = uicontrol(f, 'Style', 'text', ...
    'String', sprintf('Selected: %s', titleStr), ...
    'Units', 'normalized', 'Position', [0.1 0.9 0.8 0.1]);

ud.hCancel = uicontrol(f, 'Style', 'pushbutton', ...
    'String', 'Cancel', 'Callback', @hierarchical_select_cancel, ...
    'Units', 'normalized', 'Position', [0.1 0.1 0.2 0.1]);

ud.hOK = uicontrol(f, 'Style', 'pushbutton', ...
    'String', 'OK', 'Callback', @hierarchical_select_ok, ...
    'Units', 'normalized', 'Position', [0.3 0.1 0.2 0.1]);

set(f, 'UserData', ud);
drawnow;

uiwait(f);

if ishghandle(f)
    ud = get(f, 'UserData');
    idList = ud.idList;

    if ud.hBox.Value>1
        selID = idList(get(ud.hBox, 'Value'));

        selIdx = find(st.id==selID);
    else
        selIdx = [];
    end
    delete(f)
    drawnow;
else
    selIdx = [];
end

end

function [boxList, idList] = makeBoxList(st, selID)

idList = selID;
while idList(end)~=997 % root
    idList(end+1) = st.parent_structure_id(st.id==idList(end));
end
idList = idList(end:-1:1); % this is the tree of parents down to the selected one

% make the parent string representation
for q = 1:numel(idList)
    boxList{q} = sprintf('%s%s (%s)', repmat('  ', 1, q-1), ...
        st.acronym{st.id==idList(q)}, ...
        st.safe_name{st.id==idList(q)});
end
np = numel(idList);

% now add children
idList = [idList st.id(st.parent_structure_id==selID)'];

% make the parent string representation
for q = np+1:numel(idList)
    boxList{q} = sprintf('%s%s (%s)', repmat('  ', 1, np), ...
        st.acronym{st.id==idList(q)}, ...
        st.safe_name{st.id==idList(q)});
end

end

function hierarchical_select_update(src, ~)

f = get(src, 'Parent');
ud = get(f, 'UserData');
st = ud.st; idList = ud.idList;

selID = idList(get(src, 'Value'));

[boxList, idList] = makeBoxList(st, selID);

ud.idList = idList;
set(f, 'UserData', ud);
set(src, 'String', boxList, 'Value', find(idList==selID));

titleStr = boxList{idList==selID}; titleStr = titleStr(find(titleStr~=' ', 1):end);
set(ud.hSelTitle, 'String', sprintf('Selected: %s', titleStr));

end

% OK callback
function hierarchical_select_ok(~, ~)
uiresume(gcbf);
end

% Cancel callback
function hierarchical_select_cancel(~, ~)
ud = get(gcbf, 'UserData');
ud.hBox.Value = 1;
uiresume(gcbf);
end









