#This program reads trajectory (xyz or allxyz) and output files from Orca calculations in order to retrieve
#energies, structures, charges and other information needed to fit forcefield parameters against these trajectories
#It will also calculate contributions from Coulomb and Lennard-Jones terms, in order to achieve a better fit of torsions and angle force constants

include("geomUtils.jl")
include("topology.jl")
include("trajectoryTools.jl")
include("plotStructure.jl")



#filename
allxyzFilename = "Biphenyl_pO_pO_Torsion_r2SCAN3c_haa.allxyz"
outputFilename = "Biphenyl_pO_pO_Torsion_r2SCAN3c_haa.out"
xyzFilename = "Biphenyl_pO_pO_Torsion_r2SCAN3c_haa.xyz"


energies = readEnergies(allxyzFilename)
allxyz2xyz(allxyzFilename)
trajectory, frames, atomPositions = readTrajectory(xyzFilename)
atomNames, atomCharges, atomSpins = readCharges(outputFilename)

# Export this frame to an XYZ file
Trajectory("frame1.xyz", 'w') do out
    write(out, frames[1])
end # The do-block automatically closes the trajectory file safely

#This is very annoying, as I need the string of the xyz, to make atoms, to then get masses, to build a fragment to do a topology.
# atoms, coords, coordsXYZ = makeAtoms(methanol)
# Masses = [ustrip(atoms[i].mass) for i in eachindex(atoms)]
# newFragment = buildFragment(Masses,coordsXYZ,1,n_atoms)

#What I need is to build topology from xyz alone.
# topology = buildTopology(newFragment,elementTypeDict,atomRadiiDict)
atoms, coords, topology = buildTopology_from_xyz("frame1.xyz",elementTypeDict,atomRadiiDict)
atomTypeArray = determineAtomTypes(atoms,topology,elementTypeDict)

Rings = findRings(topology,coords,atoms,atomTypeArray,elementTypeDict)
atomTypeArray = determineAtomRingTypes(atoms,topology,Rings,atomTypeArray,elementTypeDict)

ff, fields, AtomTypes, BondTypes, AngleTypes, TorsionTypes, NonBondedTypes = readFFFile("gaff2.xml")

boundary = CubicBoundary((5.0)u"nm")
bonds = makeBonds(atoms,topology,atomTypeArray,BondTypes)
angles = makeAngles(atoms,topology,atomTypeArray,AngleTypes)
torsions, torsionLog = makeDihedrals(atoms,topology,atomTypeArray,TorsionTypes)


specific_inter_lists = (bonds,angles,torsions,)

# bond_energy = potential_energy(bonds, coord_i, coord_j, boundary, atom_i, atom_j, energy_units,
#                  velocity_i, velocity_j, step_n)


#Functions to move to dedicate Julia file
#This code uses the elementTypeDict
sigma_ = []
epsilon_ = []
for k in 1:length(atomNames[1])
    push!(sigma_,elementTypeDict[atomNames[1][k]][3])
    push!(epsilon_,elementTypeDict[atomNames[1][k]][4])

end

function energyLJ(atomNames,sigma_,epsilon_,atomPositions)

    atomPositions .= atomPositions./10 #to transform from angstrom to nm

    if size(atomPositions,1) > 1 #This means if I have atomPositions for each step in a trajectory
        @assert length(sigma_) == size(atomPositions[1],2)
        nAtoms = length(sigma_)

        LJTrajList = [] #I want an array the size of the number of structures in the trajectory
        LJTrajEnergy = []
        for k = 1:size(atomPositions,1) #iterate over each structure
            
            LJList = []
            for i = 1:nAtoms
                for j = i+1:nAtoms
                    atomRadius_i = atomRadiiDict[atomNames[1][i]] #in pm
                    atomRadius_j = atomRadiiDict[atomNames[1][j]] #in pm
                    bondLengthThreshold_ij = (atomRadius_i + atomRadius_j)/1000 #pm to nm

                    sigma_ij = (sigma_[i] + sigma_[j])/2
                    epsilon_ij = sqrt(epsilon_[i]*epsilon_[j])
                    R1 = atomPositions[k][:,i]
                    R2 = atomPositions[k][:,j]
                    r12 = norm(R2-R1)

                    #This is a hack to avoid bonded pairs
                    if r12 > first(bondLengthThreshold_ij) #nm
                        r6 = (sigma_ij/r12)^6
                        r12 = r6^2                    
                        LJ_ij = 4*epsilon_ij*(r12-r6)
                        push!(LJList,[i  j  LJ_ij])
                    end
                end
            end
            push!(LJTrajList,LJList)
            push!(LJTrajEnergy,sum(reduce(vcat,LJList)[:,3]))
        end
    end

    return LJTrajList, LJTrajEnergy
end

#This code uses the NonBondedTypes
function LJEnergy(atomNames,atomPositions,topology,atomTypeArray,NonBondedTypes)
    n_atoms = size(atomNames,1)
    LJTrajList = [] #I want an array the size of the number of structures in the trajectory
    LJTrajEnergy = []
    for k = 1:size(atomPositions,1) #iterate over each structure
        LJList = []
        for i = 1:n_atoms
            for j = i+1:n_atoms
                factor = 1.0
                ij_Bonded = findall(row -> topology.bondIndList[row,1:2] == [i,j],1:size(topology.bondIndList,1))
                ij_Angled = findall(row -> (topology.angleIndList[row,[1,3]] == [i,j] || topology.angleIndList[row,[1,3]] == [j,i]),1:size(topology.angleIndList,1))
                ij_1_4 = findall(row -> (topology.dihedralIndList[row,[1,4]] == [i,j] || topology.dihedralIndList[row,[1,4]] == [j,i]),1:size(topology.dihedralIndList,1))

                if (!isempty(ij_Bonded) || !isempty(ij_Angled))
                    continue
                end

                if !isempty(ij_1_4)
                    factor = 0.5 #this is from gaff, maybe a different factor for other forcefields
                end

                gafftype1 = atomTypeArray[i]["gafftype"]
                gafftype2 = atomTypeArray[j]["gafftype"]

                iselNonBondedTypes = filter(d -> (d["typeLJ"] == gafftype1 ), NonBondedTypes)
                jselNonBondedTypes = filter(d -> (d["typeLJ"] == gafftype2 ), NonBondedTypes)
                
                σᵢ = (iselNonBondedTypes[1]["sigma"])u"nm"
                σⱼ = (jselNonBondedTypes[1]["sigma"])u"nm"

                ϵᵢ = (iselNonBondedTypes[1]["epsilon"])u"kJ/mol"
                ϵⱼ = (jselNonBondedTypes[1]["epsilon"])u"kJ/mol"

                σᵢⱼ = (σᵢ + σⱼ)/2
                ϵᵢⱼ = sqrt(ϵᵢ*ϵⱼ)

                Rᵢ = atomPositions[k][:,i]
                Rⱼ = atomPositions[k][:,j]
                rᵢⱼ = (norm(Rⱼ-Rᵢ)*0.1)u"nm"

                rrᵢⱼ = (σᵢⱼ/rᵢⱼ)

                LJ_ij = 4*ϵᵢⱼ*(rrᵢⱼ^12-rrᵢⱼ^6)
                push!(LJList,[i  j  LJ_ij])

            end
        end
        push!(LJTrajList,LJList)
        push!(LJTrajEnergy,sum(reduce(vcat,LJList)[:,3]))

    end
    return LJTrajList, LJTrajEnergy
end


function bondsEnergy(atomNames,atomPositions,topology,atomTypeArray,BondTypes)
    #for bonds, we only need topology.bondIndList
    n_atoms = size(atomNames,1)
    n_bonds_tot = size(topology.bondIndList,1)
    
    BondTrajList = [] #I want an array the size of the number of structures in the trajectory
    BondTrajEnergy = []
    for kPositions = 1:size(atomPositions,1) #iterate over each structure
        BondList = []
        for j in 1:n_bonds_tot
            id1 = Int64(topology.bondIndList[j,1])
            id2 = Int64(topology.bondIndList[j,2])

            gafftype1 = atomTypeArray[id1]["gafftype"]
            gafftype2 = atomTypeArray[id2]["gafftype"]

            selBondTypes = filter(d -> (d["type1"] == gafftype1 && d["type2"] == gafftype2) || (d["type1"] == gafftype2 && d["type2"] == gafftype1), BondTypes)

            r12 = (norm(atomPositions[kPositions][:,id1]-atomPositions[kPositions][:,id2])*0.1)u"nm"

            if !isempty(selBondTypes)
                r0=(selBondTypes[1]["length"])u"nm"
                k=(selBondTypes[1]["k"])u"kJ * mol^-1 * nm^-2"
                currentEnergy = 0.5*k*(r12-r0)^2 
                push!(BondList,[id1 id2 currentEnergy])  
                
            else
                error("Bond parameters for atoms $id1 ($gafftype1) and $id2 ($gafftype2) were not found in BondTypes.")
            end
        end
        push!(BondTrajList,BondList)
        push!(BondTrajEnergy,sum(reduce(vcat,BondList)[:,3]))
    end


    return BondTrajList, BondTrajEnergy
end

function anglesEnergy(atomNames,atomPositions,topology,atomTypeArray,AngleTypes)
    #for bonds, we only need topology.bondIndList
    n_atoms = size(atomNames,1)
    n_angles_tot = size(topology.angleIndList,1)
    
    AngleTrajList = [] #I want an array the size of the number of structures in the trajectory
    AngleTrajEnergy = []
    for kPositions = 1:size(atomPositions,1) #iterate over each structure
        AngleList = []
        for j in 1:n_angles_tot
            id1 = Int64(topology.angleIndList[j,1])
            id2 = Int64(topology.angleIndList[j,2]) #central atom
            id3 = Int64(topology.angleIndList[j,3])

            gafftype1 = atomTypeArray[id1]["gafftype"]
            gafftype2 = atomTypeArray[id2]["gafftype"]
            gafftype3 = atomTypeArray[id3]["gafftype"]

            selAngleTypes = filter(d -> (d["type1"] == gafftype1 && d["type2"] == gafftype2 && d["type3"] == gafftype3) || (d["type1"] == gafftype3 && d["type2"] == gafftype2 && d["type3"] == gafftype1), AngleTypes)
        
            r12 = (norm(atomPositions[kPositions][:,id1]-atomPositions[kPositions][:,id2])*0.1)u"nm"
            v12 = atomPositions[kPositions][:,id1]-atomPositions[kPositions][:,id2]
            v32 = atomPositions[kPositions][:,id3]-atomPositions[kPositions][:,id2]
            v12n = v12/norm(v12)
            v32n = v32/norm(v32)
            angle123 = acos(dot(v12n,v32n)) #this is given in radian

            if !isempty(selAngleTypes)
                θ0=(selAngleTypes[1]["angle"])u"rad"
                k=(selAngleTypes[1]["k"])u"kJ/mol"
                currentEnergy = 0.5*k*(angle123-θ0)^2

                push!(AngleList,[id1 id2 id3 currentEnergy])  
            else
                error("Angle parameters for atoms $id1 ($gafftype1), $id2 ($gafftype2) and $id3 ($gafftype3) were not found in AngleTypes.")
            end
        end
        push!(AngleTrajList,AngleList)
        push!(AngleTrajEnergy,sum(reduce(vcat,AngleList)[:,4]))
    end


    return AngleTrajList, AngleTrajEnergy
end

function dihedralsEnergy(atomNames,atomPositions,topology,atomTypeArray,TorsionTypes)
    
    n_atoms = size(atomNames,1)
    n_dihedrals_tot = size(topology.dihedralIndList,1)
    
    DihedralTrajList = [] #I want an array the size of the number of structures in the trajectory
    DihedralTrajEnergy = []
    for kPositions = 1:size(atomPositions,1) #iterate over each structure
        DihedralList = []
        for j in 1:n_dihedrals_tot
            id1 = Int64(topology.dihedralIndList[j,1])
            id2 = Int64(topology.dihedralIndList[j,2]) #central atom
            id3 = Int64(topology.dihedralIndList[j,3])
            id4 = Int64(topology.dihedralIndList[j,4])

            gafftype1 = atomTypeArray[id1]["gafftype"]
            gafftype2 = atomTypeArray[id2]["gafftype"]
            gafftype3 = atomTypeArray[id3]["gafftype"]
            gafftype4 = atomTypeArray[id4]["gafftype"]

            #selAngleTypes = filter(d -> (d["type1"] == gafftype1 && d["type2"] == gafftype2 && d["type3"] == gafftype3) || (d["type1"] == gafftype3 && d["type2"] == gafftype2 && d["type3"] == gafftype1), AngleTypes)
        
            r12 = (norm(atomPositions[kPositions][:,id1]-atomPositions[kPositions][:,id2])*0.1)u"nm"
            v12 = atomPositions[kPositions][:,id1]-atomPositions[kPositions][:,id2]
            v32 = atomPositions[kPositions][:,id3]-atomPositions[kPositions][:,id2]
            v23 = -v32
            v43 = atomPositions[kPositions][:,id4]-atomPositions[kPositions][:,id3]

            v123 = cross(v12,v32) #not normalized
            v234 = cross(v23,v43) #not normalized        
            v123n = v123/norm(v123)
            v234n = v234/norm(v234)
            phi = acos(dot(v123n,v234n)) #this is given in radian
            
            #For dihedrals I want to find type1, type2, type3, type4 OR type4, type3, type2, type1
            selTorsionTypes = filter(d -> (d["type1"] == gafftype1 && d["type2"] == gafftype2 && d["type3"] == gafftype3 && d["type4"] == gafftype4) ||
                                        (d["type1"] == gafftype4 && d["type2"] == gafftype3 && d["type3"] == gafftype2 && d["type4"] == gafftype1), 
                                        TorsionTypes)
            #but I also need to contemplate wildcards, as not all four atoms may be defined. In that case
            #I want to log some error, so I know which sets of four atoms are not defined
            
            if isempty(selTorsionTypes)
                selTorsionTypes = filter(d -> (d["type1"] == "" && d["type2"] == gafftype2 && d["type3"] == gafftype3 && d["type4"] == "") ||
                                            (d["type1"] == "" && d["type2"] == gafftype3 && d["type3"] == gafftype2 && d["type4"] == ""), 
                                            TorsionTypes)
                msg = "Dihedral parameters for atoms $id1 ($gafftype1), $id2 ($gafftype2), $id3 ($gafftype3) and $id4 ($gafftype4) were not found in TorsionTypes. Wildcards were used."
            end

            if !isempty(selTorsionTypes)

                #This is not fixed yet
                if haskey(selTorsionTypes[1],"periodicity1")
                    if haskey(selTorsionTypes[1],"periodicity2")

                        periodicities = [Int(selTorsionTypes[1]["periodicity1"]),Int(selTorsionTypes[1]["periodicity2"])]
                        phases = [(selTorsionTypes[1]["phase1"])u"rad",(selTorsionTypes[1]["phase2"])u"rad"]
                        ks=[(selTorsionTypes[1]["k1"])u"kJ/mol",(selTorsionTypes[1]["k2"])u"kJ/mol"]

                        currentEnergy = ks[1]*(1+ cos(periodicities[1]*phi-phases[1]))+ks[2]*(1+ cos(periodicities[2]*phi-phases[2]))
                        push!(DihedralList,[id1 id2 id3 id4 currentEnergy]) 
                        
                    else
                        periodicities = [Int(selTorsionTypes[1]["periodicity1"])]
                        phases = [(selTorsionTypes[1]["phase1"])u"rad"]
                        ks=[(selTorsionTypes[1]["k1"])u"kJ/mol"]

                        currentEnergy = ks[1]*(1+ cos(periodicities[1]*phi-phases[1]))
                        push!(DihedralList,[id1 id2 id3 id4 currentEnergy]) 
                    end   
                end
                
            else
                error("Dihedral parameters for atoms $gafftype1, $gafftype2, $gafftype3 and $gafftype4 were not found in TorsionTypes.")           
            end

        end
        push!(DihedralTrajList,DihedralList)
        push!(DihedralTrajEnergy,sum(reduce(vcat,DihedralList)[:,5]))
    end


    return DihedralTrajList, DihedralTrajEnergy

end

LJTrajList, LJTrajEnergy = LJEnergy(atomNames,atomPositions,topology,atomTypeArray,NonBondedTypes)
BondTrajList, BondTrajEnergy = bondsEnergy(atomNames,atomPositions,topology,atomTypeArray,BondTypes)
AngleTrajList, AngleTrajEnergy = anglesEnergy(atomNames,atomPositions,topology,atomTypeArray,AngleTypes)
DihedralTrajList, DihedralTrajEnergy = dihedralsEnergy(atomNames,atomPositions,topology,atomTypeArray,TorsionTypes)

nFrames = length(frames)
fig = Figure()
ax1 = Axis(fig[1, 1], title = "Energy (kJ/mol)")
lines!(ax1,(1:nFrames),ustrip.(BondTrajEnergy))
lines!(ax1,(1:nFrames),ustrip.(AngleTrajEnergy))
lines!(ax1,(1:nFrames),ustrip.(DihedralTrajEnergy))
lines!(ax1,(1:nFrames),(energies.-minimum(energies))*2625.5002)


#routine for finding the highest energy bond in each structure
function detectHighEnergyBonds(BondTrajList)
    highEnergyIndex = []
    top10pcIndex = []
    BondList = []
    top10pcBonds = []
    for k in 1:length(BondTrajList)

        BondList = reduce(vcat,BondTrajList[k])
        val, row = findmax(BondList[:,3])
        rows_top10pc = filter(n -> BondList[n,3]/val > 0.9,(1:size(BondList,1)))
        #println(rows_top10pc)
        push!(highEnergyIndex,row)
        push!(top10pcIndex,rows_top10pc)
        top10pcBond = []
        for p = 1:length(rows_top10pc)
            push!(top10pcBond,ustrip.(BondList[rows_top10pc[p],1:2]))
        end
        push!(top10pcBonds,top10pcBond)
    end
    highlightBonds = ustrip.(BondList[highEnergyIndex,1:2])
   
    return highlightBonds, top10pcIndex, top10pcBonds

end

highlightBonds, top10pcIndex, top10pcBonds = detectHighEnergyBonds(BondTrajList)

energiesArray = [LJTrajEnergy BondTrajEnergy AngleTrajEnergy DihedralTrajEnergy energies*2625.5002u"kJ/mol"]
energyLabels = ["LennardJones","Bonds","Angles","Dihedrals","Total"]
interactivePlot(frames,energiesArray,energyLabels,atomPositions,atomPlotParams,topology,top10pcBonds)
#interactivePlot(frames,energies,atomPositions,atomPlotParams)