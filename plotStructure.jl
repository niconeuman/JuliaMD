using Colors
include("AtomParameters.jl")

function plotStructure(moleculeMasses,moleculeCoords,units::String)

    if units == "nm"
        moleculeCoords = moleculeCoords.*10
    elseif units == "angs"
        moleculeCoords = moleculeCoords
    else
        error("Distance units not correctly specified, please use either 'nm' or 'angs'")
    end
    
    nAtoms = size(moleculeMasses,1)
    cdata = zeros(nAtoms,3)

    atomColorMap = [:lightgray,:green,:green,:green,:green,:darkgrey,:darkblue,:darkred,:green,:green,:green,:green,:green,:green,:orange] #this only works when the number of elements matches the maximum atomic number. If not there is some kind of scaling so that the highest number matches the last color
    moleculeNumbers = floor.(Int64,moleculeMasses/2 .+ 0.1) #This is a hack for finding the atom numbers from the masses. It will not work when many heavy elements are included
    moleculeNumbers[moleculeNumbers.==0].=1 #This fixes H atoms, which otherwise would have zero atomic number

    #Define scale of the plot
    margin = 20.0

    xlow = minimum(moleculeCoords[:,1])-margin
    xhigh = maximum(moleculeCoords[:,1])+margin
    ylow = minimum(moleculeCoords[:,2])-margin
    yhigh = maximum(moleculeCoords[:,2])+margin
    zlow = minimum(moleculeCoords[:,3])-margin
    zhigh = maximum(moleculeCoords[:,3])+margin

    #This code is no longer used
    for k in 1:nAtoms
        if moleculeMasses[k,1] == 1
            cdata[k,:] = [0.8 0.8 0.8];
        elseif moleculeMasses[k,1] == 12
            cdata[k,:] = [0.6 0.6 0.6];
        elseif moleculeMasses[k,1] == 16
            cdata[k,:] = [0.8 0.2 0.2];
        else
            cdata[k,:] = [0.2 0.8 0.2]; #generic green for undefined atoms
        end
    end

    #bondLengthThreshold = 1.6 #This should be later changed to account for atom types
    bond_radii = [0.35;0.5;0.6;0.74;0.88;0.84;0.76;0.71;0.63;0.62;1.0;1.0;1.0;1.0;1.0;1.0;1.0;1.0;1.0;1.0]

    # factor = 1.15
    # atomRadiiDict = Dict(
    # #These covalent radii are given in pm, from Wikipedia. 
    # #In case of C, the largest radius (76 pm for sp3) is given    
    # "H" => [factor*31],
    # "B" => [factor*84],
    # "C" => [factor*76],
    # "N" => [factor*71],
    # "O" => [factor*66],   
    # "F" => [factor*57],
    # "Al" => [factor*121],
    # "Si" => [factor*111],
    # "P" => [factor*107],
    # "S" => [factor*105],
    # "Cl" => [factor*102],
    # )
    
    makeBonds = zeros(nAtoms*(nAtoms-1),6)
    currentBondMarker = 1
    
    for k in 1:nAtoms
        atomNumber1 = moleculeNumbers[k]
        atom1 = moleculeCoords[k,:]
        for l in k+1:nAtoms
            atomNumber2 = moleculeNumbers[l]
            atom2 = moleculeCoords[l,:]
            bond1_2 = atom2-atom1
            bondLengthThreshold = (bond_radii[atomNumber1]+bond_radii[atomNumber2])
            if norm(bond1_2) < bondLengthThreshold
                makeBonds[currentBondMarker,:] = [atom1 1*(atom2-atom1)] #the scaling factor may not be necessary, it came from Octave's quiver3 
                currentBondMarker += 1
            end
        end
    end

    makeBonds = makeBonds[1:currentBondMarker,:]
    
        
    # println()
    # println(makeBonds)

    fig = Figure()
    ax = Axis3(fig[1, 1], xlabel = "x label", ylabel = "y label", title = "Title", aspect = :data, limits = (xlow, xhigh, ylow, yhigh, zlow, zhigh))
    arrows3d!(ax, makeBonds[:,1],makeBonds[:,2],makeBonds[:,3],makeBonds[:,4],makeBonds[:,5],makeBonds[:,6], 
            color = :gray, tiplength = 0.0, tailradius = 0.1)
    #scatter!(ax, moleculeCoords, markersize = 20*sqrt.(moleculeMasses .+ 1), color = moleculeNumbers, colormap = atomColorMap)
    meshscatter!(ax, moleculeCoords, markersize = 0.1*sqrt.(moleculeMasses .+ 1), color = moleculeNumbers, colormap = atomColorMap[1:maximum(moleculeNumbers)])
    
    # for k = 1:nAtoms
    #     text!(ax, moleculeCoords[k,1]-0.1,moleculeCoords[k,2]+0.1,moleculeCoords[k,3]+0.1,text = string(k), fontsize = 50)
    # end
    display(fig)
    
    return 1.0
    
end

function interactivePlot(frames,energies,energyLabels,atomPositions,atomPlotParams,topology,top10pcBonds)

    #For the energies plot, now I need everything to be in kJ/mol

    if size(energies,2) == 1
        energies = (energies .- minimum(energies))
        
    else
        for k = 1:size(energies,2)
            energies[:,k] = (energies[:,k] .- minimum(energies[:,k]))
        end
    end
    #mkrSizeEnergies = 10*ones(size(energies))

    #For the structures plot
    nStructs = length(atomPositions)
    nAtoms = size(atomPositions[1],2)

    #This is for plotting with specific colors
    colors = []
    markersizes = []
    baseMarkerSize = 0.1

    for l = 1:nAtoms
            element = name(frames[1][l-1]) #because Chemfiles objects start counting from 0
            current_color = (atomPlotParams[element][2],atomPlotParams[element][3],atomPlotParams[element][4])
            current_markersize = atomPlotParams[element][1]
            push!(colors,RGB(current_color[1],current_color[2],current_color[3]))
            push!(markersizes,baseMarkerSize*current_markersize)
    end

    fig = Figure(size = (1500, 800))

    
    #Define scale of the plot
    # margin = 5.0

    # xlow = minimum(moleculeCoords[:,1])-margin
    # xhigh = maximum(moleculeCoords[:,1])+margin
    # ylow = minimum(moleculeCoords[:,2])-margin
    # yhigh = maximum(moleculeCoords[:,2])+margin
    # zlow = minimum(moleculeCoords[:,3])-margin
    # zhigh = maximum(moleculeCoords[:,3])+margin

    ax3 = Axis3(fig[1:3, 1:3], title = "Structure", aspect = :data)
    ax2 = Axis(fig[1:3, 4:6], title = "Energy (kJ/mol)")
    
    #start of slider section
    sliderEnergy =  [(label = label, range = 0:1, startvalue = 1) for label in energyLabels]
    sg0 = SliderGrid(fig[1, 7],
        sliderEnergy...;
    )
    idxEnergy = [s.value for s in sg0.sliders]

    sg1 = SliderGrid(fig[4, 1:6],
        (label = "Structure Number", range = 1:1:nStructs, startvalue = 1),
        #(label = "Band", type = IntervalSlider, range = 0:0.1:10, startvalues = (2.0, 8.0)),
        #(label = "Frequency", range = 0:0.5:50, format = "{:.1f}Hz", startvalue = 10.0),
    )
    nStruct_sl = sg1.sliders[1]
    idx_obs = sg1.sliders[1].value


    # sg2 = SliderGrid(fig[2, 7],
    #     (label = "Atom Numbers", range = 0:1, startvalue = 0),
    #     (label = "Atom Names", range = 0:1, startvalue = 0),
    #     (label = "Atom Types", range = 0:1, startvalue = 0),
    # )



    moleculeCoords = lift(nStruct_sl.value) do n
        atomPositions[n]
    end

    markerSizeEnergies = @lift(begin
        mkrSizeEnergies = fill(12, nStructs)
        mkrSizeEnergies[$idx_obs] = 20
        mkrSizeEnergies
    end)

    colorEnergies = @lift(begin
        colorsEn = fill(RGB(0.3,0.3,0.7), nStructs)
        colorsEn[$idx_obs] = RGB(0.8,0.8,0.4)
        colorsEn
    end)

    #Molecular 3-D plot
 
    makeBonds = lift(nStruct_sl.value) do n
        coords = atomPositions[n]
        bonds = zeros(size(topology.bondIndList, 1), 6)
        
        for kl in 1:size(topology.bondIndList, 1)
            id1 = Int64(topology.bondIndList[kl, 1])
            id2 = Int64(topology.bondIndList[kl, 2])
            atom1 = coords[:, id1]'
            atom2 = coords[:, id2]'
            bonds[kl, :] = [atom1 1*(atom2 - atom1)]
        end
        
        return bonds
    end

    #find which bonds contribute more to the energy to highlight



    highlightedBonds = lift(nStruct_sl.value) do n
        coords = atomPositions[n]
        nBondsHL = length(top10pcBonds[n])
        bonds = zeros(nBondsHL, 6)
        for b = 1:nBondsHL
            iHL = Int64(top10pcBonds[n][b][1])
            jHL = Int64(top10pcBonds[n][b][2])
            atom1 = coords[:,iHL]'
            atom2 = coords[:,jHL]'
            bond = [atom1 1*(atom2 - atom1)]
            bonds[b, :] = bond
        end
            # iHL = Int64(highlightBonds[n,1])
            # jHL = Int64(highlightBonds[n,2])
            # atom1 = coords[:,iHL]'
            # atom2 = coords[:,jHL]'
            # bonds = [atom1 1*(atom2 - atom1)]

        return bonds
    end
    
    meshscatter!(ax3, moleculeCoords, markersize = markersizes, color = colors)
    # arrows3d!(ax3, makeBonds[:,1],makeBonds[:,2],makeBonds[:,3],makeBonds[:,4],makeBonds[:,5],makeBonds[:,6], 
    #         color = :gray, tiplength = 0.0, tailradius = 0.1)
    arrows3d!(ax3, 
        @lift($makeBonds[:, 1]), 
        @lift($makeBonds[:, 2]), 
        @lift($makeBonds[:, 3]), 
        @lift($makeBonds[:, 4]), 
        @lift($makeBonds[:, 5]), 
        @lift($makeBonds[:, 6]), 
        color = :gray, tiplength = 0.0, shaftradius = 0.02
        )
    
    arrows3d!(ax3, 
        @lift($highlightedBonds[:, 1]), 
        @lift($highlightedBonds[:, 2]), 
        @lift($highlightedBonds[:, 3]), 
        @lift($highlightedBonds[:, 4]), 
        @lift($highlightedBonds[:, 5]), 
        @lift($highlightedBonds[:, 6]), 
        color = :lightyellow, tiplength = 0.0, shaftradius = 0.08, transparency = true
        )    



    #Energy 2-D plot
    lines_handles = []
    for i in 1:size(energies,2)
        # Check if the slider is starting at 1
        is_visible = idxEnergy[i][] == 1
        
        # Plot the line and save the handle
        l = lines!(ax2, 1:nStructs, energies[:, i], visible = is_visible)
        push!(lines_handles, l)
    end

    onany(idxEnergy...) do values...
        for i in 1:size(energies,2)
            # Update the visibility of line i directly based on slider i's value
            lines_handles[i].visible = (values[i] == 1)
        end
    end

    fig
end