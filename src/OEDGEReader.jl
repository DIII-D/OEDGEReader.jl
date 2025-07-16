module OEDGEReader
using HDF5
using OffsetArrays
using Statistics
using ScatteredInterpolation


function compute_krz!(data)
    nks = data["nks"]
    nrs = data["nrs"]
    korpg = data["korpg"]
    rvertp = data["rvertp"]
    zvertp = data["zvertp"]
    krb_ = zeros(Float64, maximum(nks) + 1, nrs)
    rc = zeros(Float64, maximum(nks), nrs)
    zc = zeros(Float64, maximum(nks), nrs)
    krb = OffsetArray(krb_, 0:size(krb_, 1)-1, 1:size(krb_, 2)) # OA will have the axes (-1:1, 0:4)
    kzb = similar(krb)
    for ir = 1:nrs
        in_ = korpg[1, ir]
        krb[0, ir] = (rvertp[1, in_] + rvertp[2, in_]) / 2.0
        kzb[0, ir] = (zvertp[1, in_] + zvertp[2, in_]) / 2.0
        for ik = 1:nks[ir]
            in_ = korpg[ik, ir]
            krb[ik, ir] = (rvertp[3, in_] + rvertp[4, in_]) / 2.0
            kzb[ik, ir] = (zvertp[3, in_] + zvertp[4, in_]) / 2.0
            rc[ik, ir] = mean(rvertp[1:4, in_])
            zc[ik, ir] = mean(zvertp[1:4, in_])
        end
    end
    data["krb"] = krb
    data["kzb"] = kzb
    data["rc"] = rc
    data["zc"] = zc
    return
end

function compute_b!(data)
    krb = data["krb"]
    kzb = data["kzb"]
    kbfs = data["kbfs"]
    nks = data["nks"]
    nrs = data["nrs"]
    korpg = data["korpg"]
    rvertp = data["rvertp"]
    zvertp = data["zvertp"]
    bts = data["bts"]
    bratio = data["bratio"]
    br = zeros(Float64, maximum(nks), nrs)
    bz = similar(br)
    bt = similar(br)
    Btot = similar(br)
    for ir = 1:nrs
        for ik = 1:nks[ir]
            br[ik, ir] = krb[ik, ir] - krb[ik-1, ir]
            bz[ik, ir] = kzb[ik, ir] - kzb[ik-1, ir]

            btot = kbfs[ik, ir] * sqrt(br[ik, ir]^2 + bz[ik, ir]^2)
            Btot[ik, ir] = sqrt(bts[ik, ir]^2 + (bts[ik, ir] * bratio[ik, ir])^2)
            btmp = btot^2 - br[ik, ir]^2 - bz[ik, ir]^2

            if (btmp > 0.0)
                bt[ik, ir] = sqrt(btmp)
            else
                #println("Warning: btmp is negative for (ik,ir) = ($ik,$ir). btmp = $btmp, br = $(br[ik,ir]), bz = $(bz[ik,ir]), btot = $btot")
                bt[ik, ir] = 0.0 # this should not happen
                # @error "btmp is negative for (ik,ir) = ($ik,$ir). btmp = $btmp"
                #
            end

            if (btot > 0.0)
                br[ik, ir] = br[ik, ir] / btot
                bz[ik, ir] = bz[ik, ir] / btot
                bt[ik, ir] = bt[ik, ir] / btot
            end
        end
    end
    data["br"] = br
    data["bz"] = bz
    data["bt"] = bt
    data["btot"] = sqrt.(br .^ 2 .+ bz .^ 2 .+ bt .^ 2)
    data["Btot"] = Btot
    data["Br"] = br .* Btot
    data["Bz"] = bz .* Btot
    data["Bt"] = bt .* Btot
    return nothing
end

offset_array(a) = OffsetArray(a, 0:size(a, 1)-1, 0:size(a, 2)-1)
function read_ncfile(fname)
    fid = h5open(fname, "r")
    data = Dict{String,Any}()

    data["rs"] = fid["RS"][]
    data["zs"] = fid["ZS"][]
    data["nrs"] = fid["NRS"][]
    data["nks"] = fid["NKS"][]
    data["area"] = fid["KAREAS"][]
    data["korpg"] = fid["KORPG"][]
    data["rvertp"] = fid["RVERTP"][]
    data["zvertp"] = fid["ZVERTP"][]
    data["rvesm"] = fid["RVESM"][]
    data["zvesm"] = fid["ZVESM"][]
    data["selfp"] = fid["IRSEP"][]
    data["qtim"] = fid["QTIM"][]
    data["kss"] = fid["KSS"][]
    data["ksb"] = offset_array(fid["KSB"][]) #      line 190 in OEDGE/comsrc/f90/mod_cgeom.f90
    data["kbfs"] = (fid["KBFS"][])
    data["kfizs"] = fid["KFIZS"][]
    data["ksmaxs"] = fid["KSMAXS"][]
    data["selfll"] = fid["IRWALL"][]
    data["crmb"] = fid["CRMB"][]
    data["crmi"] = fid["CRMI"][]
    data["emi"] = 1.602E-19
    data["cio"] = Int64(fid["CION"][])
    data["irtrap"] = Int64(fid["IRTRAP"][])
    data["cio"] = Int64(fid["CION"][])
    data["irsep"] = fid["IRSEP"][]
    data["idds"] = fid["IDDS"][]
    data["z0"] = float(fid["Z0"][])
    data["r0"] = float(fid["R0"][])
    data["knbs"] = fid["KNBS"][]
    data["knds"] = fid["KNDS"][]
    data["ktebs"] = fid["KTEBS"][]
    data["ktibs"] = fid["KTIBS"][]
    data["kteds"] = fid["KTEDS"][]
    data["ktids"] = fid["KTIDS"][]
    data["kvhs"] = fid["KVHS"][]
    data["kes"] = fid["KES"][]
    data["e_pol"] = fid["E_POL"][]
    data["e_rad"] = fid["E_RAD"][]
    data["v_rad"] = fid["EXB_R"][]
    data["v_pol"] = fid["EXB_P"][]
    data["bts"] = fid["BTS"][]
    data["bratio"] = fid["BRATIO"][]

    try
        data["absfac"] = float(fid["ABSFAC"][])
    catch
        data["absfac"] = 1.0
    end


    mesh = []
    num_cells = 0
    nrs = data["nrs"]
    nks = data["nks"]

    # Scan through the rings.
    for ir in 1:nrs
        # Scan through the knots.
        for ik in 1:nks[ir]

            # Get the cell index of this knot on this ring.
            index = data["korpg"][ik, ir]
            # Only if the area of this cell is not zero append the corners.
            if data["area"][ik, ir] != 0.0
                vertices_ = collect(zip(data["rvertp"][1:4, index], data["zvertp"][1:4, index]))
                push!(mesh, vertices_)
                num_cells = num_cells + 1

                # Print out a warning is the cell center is not within the vertices.
                # cell = mpl.path.Path(list(vertices))
                # r = rs[ir, ik]
                # z = zs[ir, ik]
            end
        end
    end
    data["mesh"] = mesh
    data["num_cells"] = num_cells
    compute_krz!(data)
    compute_b!(data)
    compute_gradT!(data)
    close(fid)
    return data
end


function read_data_2d(data, dataname; charge=nothing, scaling=1.0, fix_fill=false, no_core=false)
    """
    Reads in 2D data into a 1D array, compatible with plot_contour_polygon.

    Arguments:
    - dataname : String, name of variable in netCDF.
    - charge   : Int or String or nothing. Charge state to plot.
    - scaling  : Float64 or String. Scaling factor or special option.
    - fix_fill : Bool. Replace fill value with zero.
    - no_core  : Bool. Exclude core data.

    Returns:
    - data : Vector{Float64} of size num_cells.
    """

    # Read data with special cases
    if dataname == "Snorm"
        raw_data = data["KSB"][] ./ data.ksmaxs[:, :]
        raw_data .= abs.(raw_data .+ raw_data ./ 1.0 .- 1.0)
    elseif dataname == "blob_counts_time"
        raw_data = sum(data[dataname][], dims=3)[:, :]
    elseif dataname == "ZEFFS"
        raw_data = data["ZEFFS"][3, :, :]  # Julia is 1-based!
    else
        raw_data = data[dataname]
    end

    data_ = zeros(Float64, data["num_cells"])
    count = 1  # Julia arrays are 1-based

    # Sum over all charges if requested
    if charge == "all"
        if lowercase(dataname) == "ddlims"
            raw_data = sum(raw_data[2:end, :, :], dims=1)[:, :]
        else
            raw_data = sum(raw_data[2:end, :, :], dims=1)[:, :]
        end
    end

    for ir in 1:data["nrs"]
        for ik in 1:data["nks"][ir]
            if data["area"][ik, ir] != 0.0
                if scaling == "Ring"
                    data[count] = ir
                elseif scaling == "Knot"
                    data_[count] = ik
                else
                    if charge === nothing || charge == "all"
                        data_[count] = raw_data[ik, ir] * scaling
                    else
                        data_[count] = raw_data[ik, ir, charge] * scaling
                    end

                    if no_core && ir < self["irsep"]
                        data_[count] = NaN
                    end
                end
                count += 1
            end
        end
    end

    # if fix_fill
    #     fill_val = maximum(data)
    #     data .= ifelse.(data .== fill_val, 0.0, data)
    # end

    return data_
end

function compute_gradT!(data)
    # Computes the parallel to the field line gradients of the temperature.
    # data: Dict containing kss, ksb, nks, nrs, irsep, idds
    # valgrad: output array (nks, nrs)
    # val: input array (nks, nrs)
    # valtarg: target values (maxnds)
    data["tigs"] = calc_grad(data, "ktibs", "ktids")
    data["tegs"] = calc_grad(data, "ktebs", "ktids")
end
function calc_grad( data, val::String, valtarg::String)
    # Calculates the parallel to the field line gradients of the parameter passed in.
    # valgrad: output array (nks, nrs)
    # val: input array (nks, nrs)
    # valtarg: target values (maxnds)
    # data: Dict containing kss, ksb, nks, nrs, irsep, idds
    
    val = data[val]
    valtarg = data[valtarg]
    nrs = data["nrs"]
    nks = data["nks"]
    valgrad = zeros(Float64, maximum(nks), nrs)
    kss = data["kss"]
    ksb = data["ksb"]
    irsep = data["irsep"]
    idds = data["idds"]

    for ir in 1:nrs
        for ik in 1:nks[ir]
            if ik == 1
                dist2 = kss[ik+1, ir] - kss[ik, ir]
                if ir < irsep
                    dist1 = kss[nks[ir], ir] - kss[nks[ir]-1, ir]
                    endval = val[nks[ir]-1, ir]
                else
                    id = idds[ir, 2]
                     dist1 = kss[ik, ir] - ksb[ik-1, ir]
                    endval = valtarg[id]
                end
                if dist1 != 0.0 && dist2 != 0.0
                    valgrad[ik, ir] = ((val[ik+1, ir] - val[ik, ir]) / dist2 +
                                       (val[ik, ir] - endval) / dist1) / 2.0
                elseif dist1 != 0.0
                    valgrad[ik, ir] = (val[ik, ir] - endval) / dist1
                elseif dist2 != 0.0
                    valgrad[ik, ir] = (val[ik+1, ir] - val[ik, ir]) / dist2
                else
                    valgrad[ik, ir] = 0.0
                end
            elseif ik == nks[ir]
                dist1 = kss[ik, ir] - kss[ik-1, ir]
                if ir < irsep
                    dist2 = kss[2, ir] - kss[1, ir]
                    endval = val[2, ir]
                else
                    id = idds[ir, 1]
                    dist2 = ksb[ik, ir] - kss[ik, ir]
                    endval = valtarg[id]
                end
                if dist1 != 0.0 && dist2 != 0.0
                    valgrad[ik, ir] = ((endval - val[ik, ir]) / dist2 +
                                       (val[ik, ir] - val[ik-1, ir]) / dist1) / 2.0
                elseif dist1 != 0.0
                    valgrad[ik, ir] = (val[ik, ir] - val[ik-1, ir]) / dist1
                elseif dist2 != 0.0
                    valgrad[ik, ir] = (endval - val[ik, ir]) / dist2
                else
                    valgrad[ik, ir] = 0.0
                end
            else
                dist2 = kss[ik+1, ir] - kss[ik, ir]
                dist1 = kss[ik, ir] - kss[ik-1, ir]
                if dist1 != 0.0 && dist2 != 0.0
                    valgrad[ik, ir] = ((val[ik+1, ir] - val[ik, ir]) / dist2 +
                                       (val[ik, ir] - val[ik-1, ir]) / dist1) / 2.0
                elseif dist1 != 0.0
                    valgrad[ik, ir] = (val[ik, ir] - val[ik-1, ir]) / dist1
                elseif dist2 != 0.0
                    valgrad[ik, ir] = (val[ik+1, ir] - val[ik, ir]) / dist2
                else
                    valgrad[ik, ir] = 0.0
                end
            end
        end
    end
    return valgrad
end



name_fields = Dict("ne" => ("knbs", "m^{-3}"),
    "Te" => ("ktebs", "eV"),
    "Ti" =>  ("ktibs", "eV"),
    "Te_grad" => ("tegs", "eV/m"),
    "Ti_grad" => ("tigs", "eV/m"),
    "Vpar" => ("kvhs", "m/s"),
    "Epar" => ("kes","V/m"),
    "E_pol" =>  ("e_pol", "V/m"),
    "E_rad" => ("e_rad", "V/m"),
    "V_pol" => ("v_pol", "m/s"),
    "V_rad" => ("v_rad", "m/s"),
    "br" => ("br", "N/A"),
    "bz" => ("bz", "N/A"),
    "bt" => ("bt", "N/A"),
    "Btot" => ("Btot", "N/A"),
    "Br" => ("Br", "N/A"),
    "Bz" => ("Bz", "N/A"),
    "Bt" => ("Bt", "N/A"),
    "rc" => ("rc", "m"),
    "zc" => ("zc", "m"),
)



get_background_fields(data) = Dict(k => read_data_2d(data, v[1]) for (k, v) in name_fields)

function add_oedge_grid_points(fname; rmin=-Inf, rmax = Inf, zmin=-Inf, zmax=Inf)
    """
    Adds OEDGE grid points to the current plot.
    
    Arguments:
    - fname : String, path to the OEDGE netCDF file.
    - rmin  : Float64, minimum R coordinate for filtering.
    - rmax  : Float64, maximum R coordinate for filtering.
    - zmin  : Float64, minimum Z coordinate for filtering.
    - zmax  : Float64, maximum Z coordinate for filtering.
    
    Returns:
    - Nothing. Adds points to the current plot.
    """
    data = read_ncfile(fname)
    rc = read_data_2d(data, "rc")
    zc = read_data_2d(data, "zc")
    
    # Filter points based on the provided ranges
    mask = (rc .> rmin) .& (rc .< rmax) .& (zc .> zmin) .& (zc .< zmax)
    
    # Plot the filtered points
    return rc[mask], zc[mask]
end

function oedge_interp_data(data; interp_type=:polyharmonic, rmin=-Inf, rmax=Inf, zmin=-Inf, zmax=Inf)
    bgdata = get_background_fields(data)

    if interp_type == :polyharmonic
        interp_type = ScatteredInterpolation.Polyharmonic()
    elseif interp_type == :nearest
        interp_type = ScatteredInterpolation.NearestNeighbor()
    else
        error("Unknown interpolation type: $interp_type")
    end
    rc = read_data_2d(data, "rc")
    zc = read_data_2d(data, "zc")
    idx = findall(rc .> rmin .&& rc .< rmax .&& zc .> zmin .&& zc .< zmax)

    _oedge_interp_data = Dict()
    _oedge_interp_data["nₑ"] = ScatteredInterpolation.interpolate(interp_type, hcat(rc[idx], zc[idx])', bgdata["ne"][idx])
    _oedge_interp_data["nᵢ"] = ScatteredInterpolation.interpolate(interp_type, hcat(rc[idx], zc[idx])', bgdata["ne"][idx])
    _oedge_interp_data["Tₑ"] = ScatteredInterpolation.interpolate(interp_type, hcat(rc[idx], zc[idx])', bgdata["Te"][idx])
    _oedge_interp_data["Tᵢ"] = ScatteredInterpolation.interpolate(interp_type, hcat(rc[idx], zc[idx])', bgdata["Ti"][idx])
    _oedge_interp_data["∇Tₑ"] = ScatteredInterpolation.interpolate(interp_type, hcat(rc[idx], zc[idx])', bgdata["Te_grad"][idx])
    _oedge_interp_data["∇Tᵢ"] = ScatteredInterpolation.interpolate(interp_type, hcat(rc[idx], zc[idx])', bgdata["Ti_grad"][idx])
    _oedge_interp_data["vᵢ"] = ScatteredInterpolation.interpolate(interp_type, hcat(rc[idx], zc[idx])', bgdata["Vpar"][idx])
    _oedge_interp_data["Epar"] = ScatteredInterpolation.interpolate(interp_type, hcat(rc[idx], zc[idx])', bgdata["Epar"][idx])
    _oedge_interp_data["Br"] = ScatteredInterpolation.interpolate(interp_type, hcat(rc[idx], zc[idx])', bgdata["Br"][idx])
    _oedge_interp_data["Bz"] = ScatteredInterpolation.interpolate(interp_type, hcat(rc[idx], zc[idx])', bgdata["Bz"][idx])
    _oedge_interp_data["Bt"] = ScatteredInterpolation.interpolate(interp_type, hcat(rc[idx], zc[idx])', bgdata["Bt"][idx])
    _oedge_interp_data["Btot"] = ScatteredInterpolation.interpolate(interp_type, hcat(rc[idx], zc[idx])', bgdata["Btot"][idx])
    _oedge_interp_data["br"] = ScatteredInterpolation.interpolate(interp_type, hcat(rc[idx], zc[idx])', bgdata["br"][idx])
    _oedge_interp_data["bz"] = ScatteredInterpolation.interpolate(interp_type, hcat(rc[idx], zc[idx])', bgdata["bz"][idx])
    _oedge_interp_data["bt"] = ScatteredInterpolation.interpolate(interp_type, hcat(rc[idx], zc[idx])', bgdata["bt"][idx])
    return _oedge_interp_data
end

end
