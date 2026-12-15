using Molly
using Printf
using EzXML
import Random
include("AtomParameters.jl")
include("generateFragment.jl")
include("ffUtils.jl")

#This file contains utilities for generating structures for use with Molly, as well as structural analysis

#This is a string example of an .xyz file as produced by Orca or Chemcraft or Avogadro
#makeAtoms should be able to read this string and produce a list of atoms
# fileString = "O     0.000000000000      0.000000000000      0.000000000000
#               H    -0.000000000008      0.759336999999      0.596043000001
#               H    -0.000000000008     -0.759337000001      0.596042999999"

function makeAtoms(inputXYZ)

    lines = split(inputXYZ,"\n")
    
    if isa(tryparse(Int,lines[1]),Int) #if the first line is a number, it means that it is an xmol file (there are two lines of header)
        n_atoms = parse(Int,lines[1])
        shift_k = 2
    else 
        n_atoms = size(lines)[1]     #the file just starts with the atom labels and coordinates, so I just count the lines
        shift_k = 0
    end
    #Maybe here there is a problem with using type Any for Atoms. 
    #atoms = Vector{Any}(undef, n_atoms)
    #atoms = Vector{Molly.Atom}(undef)
    #atoms = fill(Atom(mass=0.0),0)
    atoms = []
    atomNames = []
    #This is a clean coordinate matrix, generally in Angstrom (but could be Bohr)
    coordsXYZ = Matrix{Float64}(undef, n_atoms, 3)
    

    for k = (1:n_atoms)
        line_contents = split(lines[k+shift_k])
        #I need to make a dictionary for Lennard-Jones parameters of atoms
        elementType = line_contents[1]
        atomProperties = elementTypeDict[elementType]
        atomMass = atomProperties[2]
        atomLJ_σ = atomProperties[3]
        atomLJ_ϵ = atomProperties[4]
        push!(atomNames,elementType)
        push!(atoms,Molly.Atom(mass=(atomMass)u"g/mol", σ=(atomLJ_σ)u"nm", ϵ=(atomLJ_ϵ)u"kJ * mol^-1"))

        coordsXYZ[k,:] = parse.(Float64,line_contents[2:4])./10 #to convert from angstrom to nm
    end

    #print(coordsXYZ)
    #coords = []
    #println("Initialized coords")
    #println(coords)
    #This is not really used, becuase place_atoms_at_coordinates multiplies the boundary by zero. It's a hack
    boundary = CubicBoundary((3.0)u"nm")
    coords = place_atoms_at_coordinates(n_atoms, coordsXYZ, boundary)

    #This is still not working properly, need to use place_atoms_at_coordinates 
    # for k = 1:n_atoms
    #     #println("printing SVector of coordinates")
    #     #println(SVector{3}(coordsXYZ[k,1],coordsXYZ[k,2],coordsXYZ[k,3])u"nm")
    #     push!(coords, [(coordsXYZ[k,1],coordsXYZ[k,2],coordsXYZ[k,3])u"nm"])
    #     #push!(coords, SVector{3}(coordsXYZ[k,1],coordsXYZ[k,2],coordsXYZ[k,3])u"nm")

    # end

    return atoms, atomNames, coords, coordsXYZ

end

        function random_coord(boundary::CubicBoundary{3, T}; rng=Random.default_rng()) where T
            return rand(rng, SVector{3, T}) .* boundary
        end


#This function is (not) the same (anymore) as place_atoms, but it uses XYZ coordinates from an array
function place_atoms_at_coordinates(n_atoms::Integer,
                     coordsXYZ,
                     boundary)
    rng=Random.default_rng()
    coords = SArray[]
    sizehint!(coords, n_atoms)

    ####This is what changes from place_atoms
    iXYZ = 1
    ####
    while length(coords) < n_atoms
        ####This is what changes from place_atoms
        new_random_coord = random_coord(boundary; rng=rng).*0
        # print("iXYZ: ")
        # println(iXYZ)
        # println("the new_random_coord is")
        # println(new_random_coord)
        new_coord = new_random_coord.*0 + (coordsXYZ[iXYZ,:]-[ustrip(boundary)[1], ustrip(boundary)[2], ustrip(boundary)[3]]./2)u"nm"
        # println("the new_coord is")
        # println(new_coord)
        iXYZ = iXYZ + 1
        ####
        okay = true

        if okay
            push!(coords, new_coord)
        end
    end
    return [coords...]
end

#3/09/2026: In the makeBonds, makeAngles, makeDihedrals Functions
#I should add as input the atomTypes, as well as the forcefield dictionaries
#in order to find and get the parameters from the ff

function makeAtomicInteractions(atoms,coords,totalCharge,topology,atomTypeArray,elementTypeDict,NonBondedTypes)

    atomCharges,equilCharges = assignCharges(atoms, coords, totalCharge, atomTypeArray, topology)

    nAtoms = length(atoms)
    finalAtoms = []
    
    for k = 1:nAtoms

        elementType = atomTypeArray[k]["element"]

        atomProperties = elementTypeDict[elementType]
        atomMass = atomProperties[2]
        atomType = atomTypeArray[k]["gafftype"]

        selLJTypes = filter(d -> (d["typeLJ"] == atomType), NonBondedTypes)
        atomLJ_σ = selLJTypes[1]["sigma"]
        atomLJ_ϵ = selLJTypes[1]["epsilon"]

        push!(finalAtoms,Molly.Atom(mass=(atomMass)u"g/mol", charge=(equilCharges[k]*1.602176634e-19)u"C" ,σ=(atomLJ_σ)u"nm", ϵ=(atomLJ_ϵ)u"kJ * mol^-1"))

    end


    return finalAtoms
end

function makeBonds(atoms,topology,atomTypeArray,BondTypes)
    #for bonds, we only need topology.bondIndList
    n_atoms = size(atoms,1)
    n_bonds_tot = size(topology.bondIndList,1)
    
    Interaction = []
    for j in 1:n_bonds_tot
        id1 = Int64(topology.bondIndList[j,1])
        id2 = Int64(topology.bondIndList[j,2])

        element1 = atomTypeArray[id1]["element"]
        hyb1 = atomTypeArray[id1]["hybridization"]
        class1 = atomTypeArray[id1]["class"]
        gafftype1 = atomTypeArray[id1]["gafftype"]

        element2 = atomTypeArray[id2]["element"]
        hyb2 = atomTypeArray[id2]["hybridization"]
        class2 = atomTypeArray[id2]["class"]
        gafftype2 = atomTypeArray[id2]["gafftype"]

        selBondTypes = filter(d -> (d["type1"] == gafftype1 && d["type2"] == gafftype2) || (d["type1"] == gafftype2 && d["type2"] == gafftype1), BondTypes)
        # println(id1)
        # println(gafftype1)
        # println(id2)
        # println(gafftype2)
        # println(selBondTypes)

        #k = 200_000u"kJ * mol^-1 * nm^-2"

        # if (element1 == "C")
        #     if (element2 == "C")
        #         k = 300_000u"kJ * mol^-1 * nm^-2"
        #     elseif (element2 == "O")
        #         k = 350_000u"kJ * mol^-1 * nm^-2"
        #     end
        # end

        # if (hyb1 == "sp2") && (hyb2 == "sp2")
        #     k = k*1.5
        # end
        if !isempty(selBondTypes)
            #println(selBondTypes)
            #println(selBondTypes[1]["k"])
            push!(Interaction,HarmonicBond(k=(selBondTypes[1]["k"])u"kJ * mol^-1 * nm^-2", r0=(selBondTypes[1]["length"])u"nm"))
        else
            error("Bond parameters for atoms $id1 ($gafftype1) and $id2 ($gafftype2) were not found in BondTypes.")
        end
    end


    bonds = InteractionList2Atoms(
    Vector{Int64}(topology.bondIndList[:,1]),           # First atom indices
    Vector{Int64}(topology.bondIndList[:,2]),           # Second atom indices
    Interaction
    )
    return bonds
end

function makeAngles(atoms,topology,atomTypeArray,AngleTypes)
    n_atoms = size(atoms,1)
    n_angles_tot = size(topology.angleIndList,1)
    
    Interaction = []
    for j in 1:n_angles_tot
        id1 = Int64(topology.angleIndList[j,1])
        id2 = Int64(topology.angleIndList[j,2])
        id3 = Int64(topology.angleIndList[j,3])

        element1 = atomTypeArray[id1]["element"]
        hyb1 = atomTypeArray[id1]["hybridization"]
        class1 = atomTypeArray[id1]["class"]
        gafftype1 = atomTypeArray[id1]["gafftype"]

        element2 = atomTypeArray[id2]["element"]
        hyb2 = atomTypeArray[id2]["hybridization"]
        class2 = atomTypeArray[id2]["class"]
        gafftype2 = atomTypeArray[id2]["gafftype"]

        element3 = atomTypeArray[id3]["element"]
        hyb3 = atomTypeArray[id3]["hybridization"]
        class3 = atomTypeArray[id3]["class"]
        gafftype3 = atomTypeArray[id3]["gafftype"]

        #For angles we keep the central atom fixed (type2), and allow both possibilities for type1 and type3
        selAngleTypes = filter(d -> (d["type1"] == gafftype1 && d["type2"] == gafftype2 && d["type3"] == gafftype3) || (d["type1"] == gafftype3 && d["type2"] == gafftype2 && d["type3"] == gafftype1), AngleTypes)
        # println(id1)
        # println(gafftype1)
        # println(id2)
        # println(gafftype2)
        # println(selBondTypes)

        if !isempty(selAngleTypes)
            #println(selBondTypes)
            #println(selBondTypes[1]["k"])
            push!(Interaction,HarmonicAngle(k=(selAngleTypes[1]["k"])u"kJ/mol", θ0=(selAngleTypes[1]["angle"])u"rad"))
        else
            error("Angle parameters for atoms $id1 ($gafftype1), $id2 ($gafftype2) and $id3 ($gafftype3) were not found in AngleTypes.")
        end
    end

    angles = InteractionList3Atoms(
        Vector{Int64}(topology.angleIndList[:,1]),
        Vector{Int64}(topology.angleIndList[:,2]),
        Vector{Int64}(topology.angleIndList[:,3]),
        Interaction

    )
    # angles = InteractionList3Atoms(
    #     Vector{Int64}(topology.angleIndList[:,1]),
    #     Vector{Int64}(topology.angleIndList[:,2]),
    #     Vector{Int64}(topology.angleIndList[:,3]),
    #     [HarmonicAngle(k=700.0u"kJ * mol^-1", θ0=topology.angleIndList[j,4]*pi/180.0) for j in 1:n_angles_tot]

    # )

    return angles
end


function makeDihedrals(atoms,topology,atomTypeArray,TorsionTypes)
    n_atoms = size(atoms,1)
    n_dihedral_tot = size(topology.dihedralIndList,1)
    
    torsionLog = []
    

    Interaction = []
    for j in 1:n_dihedral_tot
        id1 = Int64(topology.dihedralIndList[j,1])
        id2 = Int64(topology.dihedralIndList[j,2])
        id3 = Int64(topology.dihedralIndList[j,3])
        id4 = Int64(topology.dihedralIndList[j,4])

        element1 = atomTypeArray[id1]["element"]
        hyb1 = atomTypeArray[id1]["hybridization"]
        class1 = atomTypeArray[id1]["class"]
        gafftype1 = atomTypeArray[id1]["gafftype"]

        element2 = atomTypeArray[id2]["element"]
        hyb2 = atomTypeArray[id2]["hybridization"]
        class2 = atomTypeArray[id2]["class"]
        gafftype2 = atomTypeArray[id2]["gafftype"]

        element3 = atomTypeArray[id3]["element"]
        hyb3 = atomTypeArray[id3]["hybridization"]
        class3 = atomTypeArray[id3]["class"]
        gafftype3 = atomTypeArray[id3]["gafftype"]

        element4 = atomTypeArray[id4]["element"]
        hyb4 = atomTypeArray[id4]["hybridization"]
        class4 = atomTypeArray[id4]["class"]
        gafftype4 = atomTypeArray[id4]["gafftype"]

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
            push!(torsionLog,msg)
        end

        if !isempty(selTorsionTypes)
            #27sep2026: I need an if-statement that checks if more than one periodicity exists
            #Something like if(contains(selTorsionTypes,"periodicity2")
            #do this, etc

            #This is not fixed yet
            if haskey(selTorsionTypes[1],"periodicity1")
                if haskey(selTorsionTypes[1],"periodicity2")
                    push!(Interaction,PeriodicTorsion(periodicities = [Int(selTorsionTypes[1]["periodicity1"]),Int(selTorsionTypes[1]["periodicity2"])], phases = [(selTorsionTypes[1]["phase1"])u"rad",(selTorsionTypes[1]["phase2"])u"rad"], ks=[(selTorsionTypes[1]["k1"])u"kJ/mol",(selTorsionTypes[1]["k2"])u"kJ/mol"]))
                else
                    push!(Interaction,PeriodicTorsion(periodicities = [Int(selTorsionTypes[1]["periodicity1"])], phases = [(selTorsionTypes[1]["phase1"])u"rad"], ks=[(selTorsionTypes[1]["k1"])u"kJ/mol"]))
                end
            end
            
        else
            errorMsg = "Dihedral parameters for atoms $gafftype1, $gafftype2, $gafftype3 and $gafftype4 were not found in TorsionTypes."
            push!(torsionLog,errorMsg)
        end
    end

    torsions = InteractionList4Atoms(
        Vector{Int64}(topology.dihedralIndList[:,1]),
        Vector{Int64}(topology.dihedralIndList[:,2]),
        Vector{Int64}(topology.dihedralIndList[:,3]),
        Vector{Int64}(topology.dihedralIndList[:,4]),
        Interaction

    )


    # torsions = InteractionList4Atoms(
    #     Vector{Int64}(topology.dihedralIndList[:,1]),
    #     Vector{Int64}(topology.dihedralIndList[:,2]),
    #     Vector{Int64}(topology.dihedralIndList[:,3]),
    #     Vector{Int64}(topology.dihedralIndList[:,4]),
    #     #PeriodicTorsion(; periodicities, phases, ks, proper)
    #     #I test if the previous separate definition of interaction works instead of the following code:
    #     #[PeriodicTorsion(periodicities = [1], phases = [topology.dihedralIndList[j,5]*pi/180.0], ks=[7000.0u"kJ * mol^-1"]) for j in 1:n_dihedral_tot]
    #     Interaction
    # )

    return torsions, torsionLog
end

function determineAtomTypes(atoms,topology,elementTypeDict)
    n_atoms = size(atoms,1)
    #need to decide if I want a dictionary or an Array with Any types
    #If a Dict only accepts a key and value, I may need to nest Dicts
    #atomTypeDict = Dict()
    #I think the solution is to use an array of Dicts
    #Each Dict must tell which element it is, and which hybridization and class it belongs to (sp2, sp3, carbonyl, -CH2-, -C=O-, etc)
    atomTypeArray = Any[]
    #my_Array = Any[]
    #push!(my_array, [1, 2, 3])       # Adds a Vector{Int64}
    #push!(my_array, ["a", "b"])      # Adds a Vector{String}
    #push!(my_array, 42)              # Adds an Int64

    for j in 1:n_atoms
        mass = ustrip(atoms[j].mass) #this assumes it is given in g mol^-1

        element = keys(filter(p -> p.second[2] == mass, elementTypeDict))
        if first(element) == "H"
            atomTypeDict = Dict(
                "element" => "H",
                "hybridization" => "s",
                "class" => "H",
                "gafftype" => "",
                )
            number_neighbors, indices, neighbor_elements, neighbor_indices = findNeighbors(j,atoms,topology,elementTypeDict)

            if number_neighbors["C"] == 1
                atomTypeDict["class"] = "H-C"
                atomTypeDict["gafftype"] = "hc" #on aliphatic carbon, so far no distinction with aromatic carbon
            elseif number_neighbors["N"] == 1
                atomTypeDict["class"] = "H-N"
                atomTypeDict["gafftype"] = "hn"
            elseif number_neighbors["O"] == 1
                atomTypeDict["class"] = "H-O"
                atomTypeDict["gafftype"] = "ho"
            end

            push!(atomTypeArray,atomTypeDict)
        elseif first(element) == "C"
            atomTypeDict = Dict(
                "element" => "C",
                "hybridization" => "",
                "class" => "",
                "gafftype" => "",
                )
            
            number_neighbors, indices, neighbor_elements, neighbor_indices = findNeighbors(j,atoms,topology,elementTypeDict)

            if length(indices) == 3
                angleRowInd,angleValues = getAngles(j,neighbor_indices,topology)

                if sum(angleValues) > 335.0 #for a planar site they should add to exactly 360 degrees
                    atomTypeDict["hybridization"] = "sp2"
                else
                    atomTypeDict["hybridization"] = "sp3*" #the star is a placeholder, it could mean an empty site from a missing atom
                end

                if number_neighbors["H"] == 2
                    atomTypeDict["class"] = "=CH2"
                    atomTypeDict["gafftype"] = "c2"
                elseif number_neighbors["O"] == 2
                    atomTypeDict["class"] = "-CO2-"
                    atomTypeDict["gafftype"] = "c" #gaff carbonyl carbon
                elseif number_neighbors["C"] == 2
                    atomTypeDict["class"] = "-CX="
                    atomTypeDict["gafftype"] = "c2" #gaff sp2 carbon
                elseif number_neighbors["C"] == 3
                    atomTypeDict["class"] = "-C(bridge)="
                    atomTypeDict["gafftype"] = "c2" #gaff sp2 carbon
                elseif number_neighbors["O"] == 1 && number_neighbors["N"] == 1
                    atomTypeDict["class"] = "-CON-"
                    atomTypeDict["gafftype"] = "c" #gaff carbonyl carbon
                end
            elseif length(indices) == 4
                atomTypeDict["hybridization"] = "sp3"
                if number_neighbors["H"] == 3
                    atomTypeDict["class"] = "CH3-"
                    atomTypeDict["gafftype"] = "c3"
                elseif number_neighbors["H"] == 2 && number_neighbors["C"] == 2
                    atomTypeDict["class"] = "-CH2-"
                    atomTypeDict["gafftype"] = "c3"
                elseif number_neighbors["O"] == 1
                    atomTypeDict["class"] = "CX2O-"
                    atomTypeDict["gafftype"] = "c3"
                else
                    atomTypeDict["class"] = "-(-)C(-)-"
                    atomTypeDict["gafftype"] = "c3"
                end
            end
            
            push!(atomTypeArray,atomTypeDict)
        elseif first(element) == "N" #to do
            atomTypeDict = Dict(
                "element" => "N",
                "hybridization" => "",
                "class" => "",
                "gafftype" => "",
                )

            number_neighbors, indices, neighbor_elements, neighbor_indices = findNeighbors(j,atoms,topology,elementTypeDict)
            
            if length(indices) == 1
                atomTypeDict["hybridization"] = "sp"
                if number_neighbors["C"] == 1
                    atomTypeDict["class"] = "N≡C"
                    atomTypeDict["gafftype"] = "n1" #gaff sp1 nitrogen
                end
            elseif length(indices) == 2
                atomTypeDict["hybridization"] = "sp2"
                if number_neighbors["C"] == 1 && number_neighbors["H"] == 1
                    atomTypeDict["class"] = "C=N-H"
                    atomTypeDict["gafftype"] = "n2" #gaff sp2 nitrogen with 2 substituents
                elseif number_neighbors["C"] == 2
                    atomTypeDict["class"] = "C=N-C"
                    atomTypeDict["gafftype"] = "n2" #gaff sp2 nitrogen with 2 substituents    
                end
            elseif length(indices) == 3
                angleRowInd,angleValues = getAngles(j,neighbor_indices,topology)
                    if sum(angleValues) > 335.0 #for a planar site they should add to exactly 360 degrees
                        atomTypeDict["hybridization"] = "sp2"
                    else
                        atomTypeDict["hybridization"] = "sp3*" #the star is a placeholder, it could mean an empty site from a missing atom
                    end
                #atomTypeDict["hybridization"] = "sp2"
                if number_neighbors["C"] == 1 && number_neighbors["H"] == 2
                    atomTypeDict["class"] = "C-N-H2"
                    atomTypeDict["gafftype"] = "n3" #gaff sp3 nitrogen with 3 substituents
                elseif number_neighbors["C"] == 2 && number_neighbors["H"] == 1
                    atomTypeDict["class"] = "C-N-C,H"
                    
                    println("neighbor_indices are $neighbor_indices")
                    typedNeighbors = filter(i -> i <= length(atomTypeArray),neighbor_indices)
                    println("typedNeighbors are $typedNeighbors")
                    if any([atomTypeArray[i]["hybridization"] == "sp2" for i in typedNeighbors]) #this is kind of a hack
                        atomTypeDict["gafftype"] = "n" #gaff sp2 nitrogen in amides
                    else    
                        atomTypeDict["gafftype"] = "n3" #gaff sp3 nitrogen with 3 substituents
                    end    
                end    
            end

            push!(atomTypeArray,atomTypeDict)    
        elseif first(element) == "O" #to do
            atomTypeDict = Dict(
                "element" => "O",
                "hybridization" => "",
                "class" => "",
                "gafftype" => "",
                )

            number_neighbors, indices, neighbor_elements, neighbor_indices = findNeighbors(j,atoms,topology,elementTypeDict)
            if length(indices) == 1
                atomTypeDict["hybridization"] = "sp2"
                if number_neighbors["C"] == 1
                    atomTypeDict["class"] = "C=O"
                    atomTypeDict["gafftype"] = "o" #gaff carbonyl oxygen
                end
            elseif length(indices) == 2
                angleRowInd,angleValues = getAngles(j,neighbor_indices,topology) #This is not a good way to check for hybridization of O
                if minimum(angleValues) < 117.0 
                    atomTypeDict["hybridization"] = "sp3"
                else
                    atomTypeDict["hybridization"] = "sp2"
                end
                if number_neighbors["C"] == 1 && number_neighbors["H"] == 1
                    atomTypeDict["class"] = "C-O-H"
                    atomTypeDict["gafftype"] = "oh" #gaff alcohol oxygen
                elseif number_neighbors["C"] == 2
                    atomTypeDict["class"] = "C-O-C"
                    atomTypeDict["gafftype"] = "os" #gaff ether or ester oxygen    
                end
            end
            
            push!(atomTypeArray,atomTypeDict)    

        end

    end

    return atomTypeArray


end


function findNeighbors(j,atoms,topology,elementTypeDict)
    indices = findall(x -> x == j, topology.bondIndList)    #j will be cast as Float by itself
    #as the second coordinate in each element of the indices vector can be either 1 or 2, we can find the index for the other atom
    col_neighbors = []
    row_neighbors = []
    for k in 1:length(indices)
        indices[k][2] == 1 ? push!(row_neighbors, 2) : push!(row_neighbors, 1)
        push!(col_neighbors,indices[k][1])
    end

    neighbor_elements = []
    neighbor_indices = []
    for k in 1:length(col_neighbors)
        idx_neighbor = Int64(topology.bondIndList[col_neighbors[k],row_neighbors[k]])
        mass_neighbor = ustrip(atoms[idx_neighbor].mass) #this assumes it is given in g mol^-1
        neighbor_element = keys(filter(p -> p.second[2] == mass_neighbor, elementTypeDict))
        push!(neighbor_elements,first(neighbor_element))
        push!(neighbor_indices,idx_neighbor)
    end
    # println("The neighbor elements for this C are: ")
    # println(neighbor_elements)
    number_neighbors = Dict(
        "H" => 0,
        "C" => 0,
        "N" => 0,
        "O" => 0,
    )
    number_neighbors["H"] = length(findall(x -> x == "H", neighbor_elements))
    number_neighbors["C"] = length(findall(x -> x == "C", neighbor_elements))
    number_neighbors["O"] = length(findall(x -> x == "O", neighbor_elements))
    number_neighbors["N"] = length(findall(x -> x == "N", neighbor_elements))
    
    #I think indices and neighbor_indices are the same
    #actually not the same, indices are the coordinates to find the neighbor_indices in bondIndList
    return number_neighbors, indices, neighbor_elements, neighbor_indices
end

function getAngles(current_index,neighbor_indices,topology)

    #The following line was suggested by Gemini. It seems to work
    #It now assumes that neighbor_indices are given in increasing order, AND angles in angleIndList always have the lower index as the first column
    if length(neighbor_indices) == 2
        angleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[1] current_index neighbor_indices[2]]), 1:size(topology.angleIndList, 1))
        if isempty(angleRowInd)
            angleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[2] current_index neighbor_indices[1]]), 1:size(topology.angleIndList, 1))
        end

        angleValues = topology.angleIndList[angleRowInd,4]
    elseif length(neighbor_indices) == 3
        angleRowInd = []
        angleValues = []

        #1 and #2
        currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[1] current_index neighbor_indices[2]]), 1:size(topology.angleIndList, 1))
        println(currentAngleRowInd)
        if isempty(currentAngleRowInd)
            currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[2] current_index neighbor_indices[1]]), 1:size(topology.angleIndList, 1))
        end        
        if !isempty(currentAngleRowInd)
            push!(angleRowInd,first(currentAngleRowInd))
            push!(angleValues,first(topology.angleIndList[currentAngleRowInd,4]))
        end
        currentAngleRowInd = [] #I reset the value, otherwise the isempty statement will not work
        #1 and #3
        currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[1] current_index neighbor_indices[3]]), 1:size(topology.angleIndList, 1))
        if isempty(currentAngleRowInd)
            currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[3] current_index neighbor_indices[1]]), 1:size(topology.angleIndList, 1))
        end
        if !isempty(currentAngleRowInd)
            push!(angleRowInd,first(currentAngleRowInd))
            push!(angleValues,first(topology.angleIndList[currentAngleRowInd,4]))
        end
        currentAngleRowInd = [] #I reset the value, otherwise the isempty statement will not work
        #2 and #3
        currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[2] current_index neighbor_indices[3]]), 1:size(topology.angleIndList, 1))
        if isempty(currentAngleRowInd)
            currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[3] current_index neighbor_indices[2]]), 1:size(topology.angleIndList, 1))
        end
        if !isempty(currentAngleRowInd)
            push!(angleRowInd,first(currentAngleRowInd))
            push!(angleValues,first(topology.angleIndList[currentAngleRowInd,4]))
        end

    elseif length(neighbor_indices) == 4
        angleRowInd = []
        angleValues = []

        #1 and #2
        currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[1] current_index neighbor_indices[2]]), 1:size(topology.angleIndList, 1))
        if isempty(currentAngleRowInd)
            currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[2] current_index neighbor_indices[1]]), 1:size(topology.angleIndList, 1))
        end
        if !isempty(currentAngleRowInd)
            push!(angleRowInd,first(currentAngleRowInd))
            push!(angleValues,first(topology.angleIndList[currentAngleRowInd,4]))
        end
        currentAngleRowInd = [] #I reset the value, otherwise the isempty statement will not work
        #1 and #3
        currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[1] current_index neighbor_indices[3]]), 1:size(topology.angleIndList, 1))
        if isempty(currentAngleRowInd)
            currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[3] current_index neighbor_indices[1]]), 1:size(topology.angleIndList, 1))
        end
        if !isempty(currentAngleRowInd)
            push!(angleRowInd,first(currentAngleRowInd))
            push!(angleValues,first(topology.angleIndList[currentAngleRowInd,4]))
        end
        currentAngleRowInd = [] #I reset the value, otherwise the isempty statement will not work
        #1 and #4
        currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[1] current_index neighbor_indices[4]]), 1:size(topology.angleIndList, 1))
        if isempty(currentAngleRowInd)
            currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[4] current_index neighbor_indices[1]]), 1:size(topology.angleIndList, 1))
        end
        if !isempty(currentAngleRowInd)
            push!(angleRowInd,first(currentAngleRowInd))
            push!(angleValues,first(topology.angleIndList[currentAngleRowInd,4]))
        end
        currentAngleRowInd = [] #I reset the value, otherwise the isempty statement will not work
        #2 and #3
        currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[2] current_index neighbor_indices[3]]), 1:size(topology.angleIndList, 1))
        if isempty(currentAngleRowInd)
            currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[3] current_index neighbor_indices[2]]), 1:size(topology.angleIndList, 1))
        end
        if !isempty(currentAngleRowInd)
            push!(angleRowInd,first(currentAngleRowInd))
            push!(angleValues,first(topology.angleIndList[currentAngleRowInd,4]))
        end
        currentAngleRowInd = [] #I reset the value, otherwise the isempty statement will not work  
        #2 and #4
        currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[2] current_index neighbor_indices[4]]), 1:size(topology.angleIndList, 1))
        if isempty(currentAngleRowInd)
            currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[4] current_index neighbor_indices[2]]), 1:size(topology.angleIndList, 1))
        end
        if !isempty(currentAngleRowInd)
            push!(angleRowInd,first(currentAngleRowInd))
            push!(angleValues,first(topology.angleIndList[currentAngleRowInd,4]))
        end
        currentAngleRowInd = [] #I reset the value, otherwise the isempty statement will not work
        #3 and #4
        currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[3] current_index neighbor_indices[4]]), 1:size(topology.angleIndList, 1))
        if isempty(currentAngleRowInd)
            currentAngleRowInd = findall(i -> @view(topology.angleIndList[i, 1:3]) == vec([neighbor_indices[4] current_index neighbor_indices[3]]), 1:size(topology.angleIndList, 1))
        end
        if !isempty(currentAngleRowInd)
            push!(angleRowInd,first(currentAngleRowInd))
            push!(angleValues,first(topology.angleIndList[currentAngleRowInd,4]))
        end                    
    end

    return angleRowInd,angleValues
end

function findRings(topology,coords,atoms,atomTypeArray,elementTypeDict)
#This function finds rings of atoms by walking a tree of neighbors of each atom.
    #Definition of algorithm parameters
    minRingSize = 4 #4-atom rings are contemplated in gaff
    regularityTol = 0.02u"nm" #for a regular polygon, all atoms are at the same distance from the centroid

    allAtomList = 1:size(topology.atomIndList,1)
    #I want a relatively large searchRadius, so it is less likely that only half a Ring is found, which would make
    #the algorithm less efficient
    searchRadius = 0.6u"nm" #radius in nm where it will search for bonded atoms (benzene has d = 0.28 nm (r = 0.14 nm) approx)
    currAtom = 1 #It will start from the first atom, until it reaches the last one in the topology, but it will not go one-by-one, as it would then have enormous complexity
    atomIndicesInSphere = []
    neighbor_elements = []
    neighbor_indices = []
    #Here the loop should start
    Rings = []
    while currAtom <= allAtomList[end]

        if atomTypeArray[currAtom]["element"] == "H"
            currAtom += 1
            continue
        end

        sphereCenter = coords[currAtom]
        atomIndicesInSphere = findall(i -> norm(coords[i]-sphereCenter) < searchRadius, allAtomList)
        
        _, _, neighbor_elements, neighbor_indices = findNeighbors(currAtom,atoms,topology,elementTypeDict)

        #Here I'm starting the logic to start building the rings
        #I have to use filter because I want a subset of the atomIndicesInSphere vector
        nonHIndicesInSphere = filter(i -> atomTypeArray[i]["element"] != "H", atomIndicesInSphere)
        sp2IndicesInSphere = filter(i -> atomTypeArray[i]["hybridization"] == "sp2", nonHIndicesInSphere)

        #println("atomIndicesInSphere are $atomIndicesInSphere")
        #println("nonHIndicesInSphere are $nonHIndicesInSphere")
        #println("sp2IndicesInSphere are $sp2IndicesInSphere")

        #This is 
        if length(sp2IndicesInSphere) < minRingSize
            currAtom += 1
            continue
        end

        #the previous code is simpler to screen only for sp2 carbons
        #Now I want to screen C who have at least 2 neighbors that are also sp2
        keepInd = []
        for k = 1:length(sp2IndicesInSphere)
            id1 = sp2IndicesInSphere[k]
            _, _, neighbor_elements, neighbor_indices = findNeighbors(id1,atoms,topology,elementTypeDict)
            sp2neighbors = filter(i -> atomTypeArray[i]["hybridization"] == "sp2", neighbor_indices)
            if length(sp2neighbors) >= 2 #6oct2026: maybe this should be == 2
                push!(keepInd,id1)
            end    
        end

        if length(keepInd) < minRingSize
            currAtom += 1
            continue
        end

        if length(Rings) >=1 && Rings[end] == keepInd
            currAtom += 1
            continue
        end

        keep_sp2IndicesInSphere = keepInd
        #println("keep_sp2IndicesInSphere are $keep_sp2IndicesInSphere")

        #Now I need to validate that the atoms kept indeed form a ring
        ringCentroid = sum(coords[keep_sp2IndicesInSphere,:],dims=1)/length(keep_sp2IndicesInSphere)
        #println("The ringCentroid coordinates are $ringCentroid")
        
        keptAtomsDistance2Centroid = norm.(coords[keep_sp2IndicesInSphere,:].-ringCentroid)
        meanDistance = sum(keptAtomsDistance2Centroid)/length(keptAtomsDistance2Centroid)
        maxDeviation = maximum(keptAtomsDistance2Centroid .- meanDistance)

        if length(keep_sp2IndicesInSphere) <= 6 #(4-, 5- or 6-membered ring)
            if maxDeviation < regularityTol #This is basically checking that all atoms in keep_sp2IndicesInSphere fulfill this condition
                push!(Rings,keep_sp2IndicesInSphere)
            end
        elseif length(keep_sp2IndicesInSphere) == 10 #fused benzene rings
            distThrCenterFused = 0.1u"nm"
            #println("keep_sp2IndicesInSphere is $keep_sp2IndicesInSphere")
            centerAtomsIndices = filter(i -> norm(coords[i,:].-ringCentroid) < distThrCenterFused, keep_sp2IndicesInSphere)
            #println("centerAtomsIndices is $centerAtomsIndices")
            nonCenterAtomIndices = setdiff(keep_sp2IndicesInSphere,centerAtomsIndices) #order is important!!
            #println("nonCenterAtomIndices is $nonCenterAtomIndices")
            
            Ring1 = []
            Ring2 = []

            k = 0
            ringRadius = 0.16u"nm" #This is manually chosen for a benzene ring

            #try to find the first index which is further away from the centerAtoms
            for l = 1:length(nonCenterAtomIndices)

                dist_l_toCentroid = norm(coords[nonCenterAtomIndices[l],:]-ringCentroid)
                println("l is $l")
                println("dist_l_toCentroid is $dist_l_toCentroid")
                if dist_l_toCentroid > 1.5*ringRadius
                    
                    k = l
                    break
                end
            end
            println("k is $k")
            
            #push!(Ring1,nonCenterAtomIndices[k])
            
            ringCentroid1 = (coords[nonCenterAtomIndices[k],:] + sum(coords[centerAtomsIndices,:],dims=1))/3
            

            for k = 1:length(nonCenterAtomIndices)
                if norm(coords[nonCenterAtomIndices[k],:]-ringCentroid1) < 1.25*ringRadius #this 1.25 was hand-tuned, the algorithm should be more robust
                    push!(Ring1,nonCenterAtomIndices[k])
                else
                    push!(Ring2,nonCenterAtomIndices[k])
                end
            end
            println("Ring1 is $Ring1")
            println("Ring2 is $Ring2")

            if (length(Ring1) + length(Ring2) + length(centerAtomsIndices)) == 10            
                append!(Ring1,centerAtomsIndices)
                append!(Ring2,centerAtomsIndices)

            end
            if Ring1 ∉ Rings  #any([Ring1 != Rings[i] for i in eachindex(Rings)])
                push!(Rings,Ring1)
            end
            if Ring2 ∉ Rings # any([Ring2 != Rings[i] for i in eachindex(Rings)])
                push!(Rings,Ring2)
            end
        
        elseif length(keep_sp2IndicesInSphere) == 12 #linked benzene rings
            distThrCenterFused = 0.12u"nm"
            println("keep_sp2IndicesInSphere is $keep_sp2IndicesInSphere")
            centerAtomsIndices = filter(i -> norm(coords[i,:].-ringCentroid) < distThrCenterFused, keep_sp2IndicesInSphere)
            println("centerAtomsIndices is $centerAtomsIndices")
            nonCenterAtomIndices = setdiff(keep_sp2IndicesInSphere,centerAtomsIndices) #order is important!!
            println("nonCenterAtomIndices is $nonCenterAtomIndices")

            Ring1 = []
            Ring2 = []

            #I'm going to use a different approach, which is to setup a vector between centerAtomsIndices
            #then all vectors involving the ringCentroid and each atom either have angles smaller or larger than 90 º with this vector

            vec2 = zeros(3)
            if length(centerAtomsIndices) == 2
                vec2 = coords[centerAtomsIndices[2],:]-ringCentroid
                vec2 = vec2/norm(vec2)
            end

            for k = 1:length(keep_sp2IndicesInSphere)
                vec_k = coords[keep_sp2IndicesInSphere[k],:]-ringCentroid
                vec_k = vec_k/norm(vec_k)

                if dot(vec_k,vec2) > 0
                    push!(Ring2,keep_sp2IndicesInSphere[k])
                else
                    push!(Ring1,keep_sp2IndicesInSphere[k])
                end

            end

            if (length(Ring1) + length(Ring2)) == 12            
                if Ring1 ∉ Rings  #any([Ring1 != Rings[i] for i in eachindex(Rings)])
                    push!(Rings,Ring1)
                end
                if Ring2 ∉ Rings # any([Ring2 != Rings[i] for i in eachindex(Rings)])
                    push!(Rings,Ring2)
                end                

            end


            #println("")

            
        end

        #How do I iterate currAtom? Do I want it to skip all atoms that were already in my previous list?
        #probably not, because I could have fused rings, or biaryls which are not complete, but have some atoms
        #in my keep_sp2IndicesInSphere list (or the other larger lists)
        currAtom += 1


        #nBonded_to_Current = length(neighbor_elements)

        #This code made some lists, but I did not really understand it
        # possibleRings =  []
        # remainderIndicesInSphere = nonHIndicesInSphere #This will be reduced as the possible Rings grow
        # println(remainderIndicesInSphere)
        # k = 1
        # id1 = nonHIndicesInSphere[1]
        # possibleCurrentRing = []
        # bondFound = true
        # while k <= length(nonHIndicesInSphere)
            
        #     if bondFound == false
        #         id1 = nonHIndicesInSphere[k]
        #     end

        #     for l = 1:length(remainderIndicesInSphere)
        #         id2 = remainderIndicesInSphere[l]

        #         #This attempts to find if there is a bond between atoms id1 and id2 (which are eligible indices in the sphere)
        #         bondRowInd1_2  = findall(all(topology.bondIndList[:,1:2] .== [id1 id2], dims=2))
        #         bondRowInd2_1  = findall(all(topology.bondIndList[:,1:2] .== [id2 id1], dims=2))

        #         if !isempty(bondRowInd1_2)
        #             #println(bondRowInd1_2)
        #             push!(possibleCurrentRing,id1)
        #             push!(possibleCurrentRing,id2)
        #             #I get the new first member in the bond search
        #             id1 = possibleCurrentRing[end]
        #             filter!(x -> (x != id1 || x != id2), remainderIndicesInSphere)                   
        #         elseif !isempty(bondRowInd2_1) #As the bonds in bondIndList are unique, either none or one of these CartesianIndex variables can be nonempty
        #             #println(bondRowInd2_1)
        #             push!(possibleCurrentRing,id2)
        #             push!(possibleCurrentRing,id1)
        #             #I get the new first member in the bond search
        #             id1 = possibleCurrentRing[end]
        #             filter!(x -> (x != id1 || x != id2), remainderIndicesInSphere)
        #         else
        #             #what happens if there is no bond between id1 and any other atom in the sphere?
        #             #I think this is unlikely
        #             #I am not sure if the following code is correct
        #             #id1 = remainderIndicesInSphere[1]
        #             bondFound = false
        #         end
        #         println("k is $k and l is $l")
        #         println("id1 is $id1 and id2 is $id2")
        #         println(remainderIndicesInSphere)
        #         println("possibleCurrentRing is $possibleCurrentRing")
        #         #I am not sure why this is necessary, but if not I get BoundsError
        #         if l == length(remainderIndicesInSphere)
        #             break
        #         end
        #     end

        #     push!(possibleRings,possibleCurrentRing)
        #     k = k + 1
        # end

        # println(possibleRings)       
        #until here. If uncommented it may work, but not in the way I want it to.

        #break for Debugging (using break erases the local scope)
        #break
    end
    return Rings #, currAtom, neighbor_elements, neighbor_indices, atomIndicesInSphere #only returning for testing the function
end

function determineAtomRingTypes(atoms,topology,Rings,atomTypeArray,elementTypeDict)

    alreadyTyped = [] #indices that have already been typed, so types are not overwritten
    #This is a script to find ring links. First I screen for the Rings that have 6 members
    ringID = filter(i -> length(Rings[i]) == 6, 1:length(Rings))

    nRings6 = length(ringID)
    #This is a flag to label atoms as cq, if cp was already assigned to the same ring
    cpUsed = false
    if nRings6 > 1
        for k = 1:nRings6
            cpUsed = false
            for l = k+1:nRings6
                for id1 in Rings[ringID[k]] 
                    for id2 in Rings[ringID[l]]

                        linked12 = filter(i -> (topology.bondIndList[i,1:2] == [id1,id2] || topology.bondIndList[i,1:2] == [id2,id1]), 1:size(topology.bondIndList,1))
                        if !isempty(linked12)
                            #assign a linking type to this atom, like cp or cq
                            #then push into alreadyTyped
                            if atomTypeArray[id1]["element"] == "C" && atomTypeArray[id2]["element"] == "C"
                                if cpUsed == false 
                                    atomTypeArray[id1]["gafftype"] = "cp"
                                    atomTypeArray[id2]["gafftype"] = "cp"
                                    cpUsed = true
                                else
                                    atomTypeArray[id1]["gafftype"] = "cq"
                                    atomTypeArray[id2]["gafftype"] = "cq"                                    
                                end
                            end

                            push!(alreadyTyped,id1)
                            push!(alreadyTyped,id2)
                        end
                    end

                end
            end
        end
    end

    #println("alreadyTyped atoms are: $alreadyTyped")
    for ring in Rings
        #println(ring)
        for id in ring
            #println(id)
            if id ∈ alreadyTyped
                #println("$id was already typed")
                continue
            else
                #println("$id was not already typed")
                element = atomTypeArray[id]["element"]
                 
                gafftype = atomTypeArray[id]["gafftype"]
                if element == "C" && gafftype == "c2"
                    #println("the current atom $id was c2 and now it should be ca")
                    atomTypeArray[id]["gafftype"] = "ca" #aromatic carbon
                    push!(alreadyTyped,id)
                    #Now I need to take care of the H atoms linked to these C atoms
                    number_neighbors, indices, neighbor_elements, neighbor_indices = findNeighbors(id,atoms,topology,elementTypeDict)
                    #println(neighbor_elements)
                    #println(neighbor_indices)
                    i_idH = findall(i -> neighbor_elements[i] == "H", 1:length(neighbor_elements))
                    #println(i_idH)
                    idH = neighbor_indices[i_idH]
                    #println(idH)
                    #println(atomTypeArray[idH])
                    if !isempty(idH)
                        atomTypeArray[first(idH)]["gafftype"] = "ha" #hydrogen bound to aromatic carbon
                    end                    
                end
            end

        end

    end


    return atomTypeArray

end

#Output and File Formats############################################################################
function printXYZ(fragment::SimpleFragment)

    nAtoms = fragment.nAtoms

    for k = 1:nAtoms
        mass = fragment.Masses[k]
        element = keys(filter(p -> p.second[2] == mass, elementTypeDict))
        xk = round(fragment.Coords[k,1]+0e-6, digits = 6)
        yk = round(fragment.Coords[k,2]+0e-6, digits = 6)
        zk = round(fragment.Coords[k,3]+0e-6, digits = 6)

        @printf("%s   %f   %f   %f \n", first(element), xk, yk, zk)
        #println(first(element), "\t", xk, "\t", yk, "\t", zk)
    end


end

function printPDB(fragment::SimpleFragment, )


end

#This function is meant to read and parse forcefield xml files using EzXML
function readFFFile(filename::String)
    ff = readxml(filename)
    ForceField = root(ff)

    fields = []
    AtomTypes = []
    BondTypes = []
    AngleTypes = []
    TorsionTypes = []
    NonBondedTypes = []
    for field in eachelement(ForceField)
        #field_name = field["name"]
        #field_name = nodecontent(field)
        push!(fields,field)
        
            if nodename(field) == "AtomTypes"
                
                for atomtype in eachelement(field)
                    #println(atomtype)
                    push!(AtomTypes,atomtype)
                end
                #println(field)
            elseif nodename(field) == "HarmonicBondForce"
                for bondtype in eachelement(field)
                    #example: <Bond type1="n2" type2="sy" length="0.1544" k="411220.256"/>
                    bondtype_content = split(string(bondtype))
                    #println(bondtype_content)
                    if length(bondtype_content) == 5
                        type1_field = bondtype_content[2]
                        type1_field = replace(type1_field, r"[\"\\/]" => "")
                        type1 = split(type1_field,"=")
                        #println(type1[2])

                        type2_field = bondtype_content[3]
                        type2_field = replace(type2_field, r"[\"\\/]" => "")
                        type2 = split(type2_field,"=")

                        length_field = bondtype_content[4]
                        length_field = replace(length_field, r"[\"\\/]" => "")
                        bondlength = split(length_field,"=")
                        #println(bondlength)
                        bondlength_value = parse(Float64,bondlength[2])

                        k_field = bondtype_content[5]
                        k_field = replace(k_field, r"[\"\\/>]" => "")
                        bond_k = split(k_field,"=")
                        #println(bond_k)
                        k_value = parse(Float64,bond_k[2])
                    end
                    bondType = Dict(
                        "type1" => type1[2],
                        "type2" => type2[2],
                        "length" => bondlength_value,
                        "k" => k_value
                    )

                    #println(bondtype_content)
                    push!(BondTypes,bondType)
                end
            elseif nodename(field) == "HarmonicAngleForce"
                for angletype in eachelement(field)
                    #example: <Angle type1="c2" type2="c2" type3="s4" angle="2.09160257559" k="541.802896"/>
                    
                    angletype_content = split(string(angletype))
                    #println(bondtype_content)
                    if length(angletype_content) == 6
                        type1_field = angletype_content[2]
                        type1_field = replace(type1_field, r"[\"\\/]" => "")
                        type1 = split(type1_field,"=")
                        #println(type1[2])

                        type2_field = angletype_content[3]
                        type2_field = replace(type2_field, r"[\"\\/]" => "")
                        type2 = split(type2_field,"=")

                        type3_field = angletype_content[4]
                        type3_field = replace(type3_field, r"[\"\\/]" => "")
                        type3 = split(type3_field,"=")

                        angle_field = angletype_content[5]
                        angle_field = replace(angle_field, r"[\"\\/]" => "")
                        bondangle = split(angle_field,"=")
                        #println(bondlength)
                        angle_value = parse(Float64,bondangle[2])

                        k_field = angletype_content[6]
                        k_field = replace(k_field, r"[\"\\/>]" => "")
                        angle_k = split(k_field,"=")
                        #println(bond_k)
                        k_value = parse(Float64,angle_k[2])
                    end
                    angleType = Dict(
                        "type1" => type1[2],
                        "type2" => type2[2],
                        "type3" => type3[2],
                        "angle" => angle_value,
                        "k" => k_value
                    )

                    #println(bondtype_content)
                    push!(AngleTypes,angleType)
                end                
            elseif nodename(field) == "PeriodicTorsionForce"
                for torsiontype in eachelement(field)
                    #example: <Proper type1="c3" type2="p3" type3="c" type4="c3" periodicity1="2" phase1="3.14159265359" k1="6.434992"/>
                    #example: <Improper type1="ca" type2="" type3="" type4="ha" periodicity1="2" phase1="3.14159265359" k1="4.6024"/>
                    
                    torsiontype_content = split(string(torsiontype))
                    #println(bondtype_content)
                    if length(torsiontype_content) >= 8 #but there can be more
                        type1_field = torsiontype_content[2]
                        type1_field = replace(type1_field, r"[\"\\/]" => "")
                        type1 = split(type1_field,"=")
                        #println(type1[2])

                        type2_field = torsiontype_content[3]
                        type2_field = replace(type2_field, r"[\"\\/]" => "")
                        type2 = split(type2_field,"=")

                        type3_field = torsiontype_content[4]
                        type3_field = replace(type3_field, r"[\"\\/]" => "")
                        type3 = split(type3_field,"=")

                        type4_field = torsiontype_content[5]
                        type4_field = replace(type4_field, r"[\"\\/]" => "")
                        type4 = split(type4_field,"=")

                        period1_field = torsiontype_content[6]
                        period1_field = replace(period1_field, r"[\"\\/]" => "")
                        period1 = split(period1_field,"=")
                        
                        period1_value = parse(Float64,period1[2])

                        phase1_field = torsiontype_content[7]
                        phase1_field = replace(phase1_field, r"[\"\\/]" => "")
                        phase1 = split(phase1_field,"=")
                        
                        phase1_value = parse(Float64,phase1[2])


                        k1_field = torsiontype_content[8]
                        k1_field = replace(k1_field, r"[\"\\/>]" => "")
                        torsion_k1 = split(k1_field,"=")
                        #println(bond_k)
                        k1_value = parse(Float64,torsion_k1[2])

                        if length(torsiontype_content) >= 11
                            period2_field = torsiontype_content[9]
                            period2_field = replace(period2_field, r"[\"\\/]" => "")
                            period2 = split(period2_field,"=")                     
                            period2_value = parse(Float64,period2[2])

                            phase2_field = torsiontype_content[10]
                            phase2_field = replace(phase2_field, r"[\"\\/]" => "")
                            phase2 = split(phase2_field,"=")
                            phase2_value = parse(Float64,phase2[2])

                            k2_field = torsiontype_content[11]
                            k2_field = replace(k2_field, r"[\"\\/>]" => "")
                            torsion_k2 = split(k2_field,"=")
                            k2_value = parse(Float64,torsion_k2[2])
                        end
                    end
                    if @isdefined period2_value
                        torsionType = Dict(
                            "type1" => type1[2],
                            "type2" => type2[2],
                            "type3" => type3[2],
                            "type4" => type4[2],
                            "periodicity1" => period1_value,
                            "phase1" => phase1_value,
                            "k1" => k1_value,
                            "periodicity2" => period2_value,
                            "phase2" => phase2_value,
                            "k2" => k2_value
                        )
                    else
                        torsionType = Dict(
                            "type1" => type1[2],
                            "type2" => type2[2],
                            "type3" => type3[2],
                            "type4" => type4[2],
                            "periodicity1" => period1_value,
                            "phase1" => phase1_value,
                            "k1" => k1_value
                        )
                    end
                    #println(bondtype_content)
                    push!(TorsionTypes,torsionType)
                end
            elseif nodename(field) == "NonbondedForce"
                for nonbondedtype in eachelement(field)
                    nonbondedtype_content = split(string(nonbondedtype))
                    #println(nonbondedtype_content)
                    if length(nonbondedtype_content) == 4 
                        typeLJ_field = nonbondedtype_content[2]
                        typeLJ_field = replace(typeLJ_field, r"[\"\\/]" => "")
                        typeLJ = split(typeLJ_field,"=")

                        sigma_field = nonbondedtype_content[3]
                        sigma_field = replace(sigma_field, r"[\"\\/]" => "")
                        sigma = split(sigma_field,"=")
                        sigma_value = parse(Float64,sigma[2])

                        epsilon_field = nonbondedtype_content[4]
                        epsilon_field = replace(epsilon_field, r"[\"\\/>]" => "")
                        epsilon = split(epsilon_field,"=")
                        epsilon_value = parse(Float64,epsilon[2])
                    
                        nonbondedType = Dict(
                            "typeLJ" => typeLJ[2],
                            "sigma" => sigma_value,
                            "epsilon" => epsilon_value
                        )
                        push!(NonBondedTypes,nonbondedType)
                    end #the definition of the Dict is inside the if-statement. This is different than for the other fields.
                end
            end

        #end
        #println(field)
    end
    return ff, fields, AtomTypes, BondTypes, AngleTypes, TorsionTypes, NonBondedTypes
end

#ff = MolecularForceField(Float32,"gaff2.xml")