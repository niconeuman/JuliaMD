using Molly
using GLMakie
GLMakie.activate!(px_per_unit = 3.0)
using Colors
import Random
include("generateFragment.jl")
include("manipulateFragment.jl")
include("plotStructure.jl")
include("topology.jl")

include("geomUtils.jl")
include("AtomParameters.jl")
include("inputStructures.jl")



boundary = CubicBoundary((4.0)u"nm")
temp = 298.0u"K"

ff, fields, AtomTypes, BondTypes, AngleTypes, TorsionTypes, NonBondedTypes = readFFFile("gaff2.xml")

#25sep2026: makeAtoms should be able to read the Lennard-Jones parameters
#However, the current implementation is based only on the element names
#If I want to use something like gaff2, I need to first assign atomTypes to all atoms in the structure
#For this I need to make the topology, and topology may or may not use the output of makeAtoms
#Either I make buildTopology work only on the xyz file, with no dependencies,
#or somehow I make a second function that assigns to the atoms, the correct Lennard-Jones parameters
#I also have a problem with charges, since these are specific for each molecule.

atoms, atomNames, coords, coordsXYZ = makeAtoms(Acrylic_Methacrylate_Polymers_b)
for k = 1:size(coords,1)
        coords[k] = coords[k] + [1.0u"nm",1.0u"nm",1.0u"nm"]
end 

n_atoms = length(atoms)

Masses = [ustrip(atoms[i].mass) for i in eachindex(atoms)]
velocities = [random_velocity((atoms[i].mass), 0.2*temp) for i in 1:n_atoms]
newFragment = buildFragment(Masses,coordsXYZ,1,n_atoms)

topology = buildTopology(newFragment,elementTypeDict,atomRadiiDict)
atomTypeArray = determineAtomTypes(atoms,topology,elementTypeDict)

bonds = makeBonds(atoms,topology,atomTypeArray,BondTypes)
angles = makeAngles(atoms,topology,atomTypeArray,AngleTypes)
torsions, torsionLog = makeDihedrals(atoms,topology,atomTypeArray,TorsionTypes)
totalCharge = 0.0
finalAtoms = makeAtomicInteractions(atoms,coords,totalCharge,topology,atomTypeArray,elementTypeDict,NonBondedTypes)

specific_inter_lists = (bonds,angles,torsions,)

Rings = findRings(topology,coords,atoms,atomTypeArray,elementTypeDict)


# All pairs apart from bonded pairs are eligible for non-bonded interactions
#This should also be done in a specific function that loops over bonded atoms (and also consider second and third neighbors)
eligible = trues(n_atoms, n_atoms)

#this is to remove all bonded pairs
for k in 1:size(topology.bondIndList,1)
        id1 = Int64(topology.bondIndList[k,1])
        id2 = Int64(topology.bondIndList[k,2])
        eligible[id1,id2] = false
        eligible[id2,id1] = false
end
#this is to remove all 1-3 pairs
for k in 1:size(topology.angleIndList,1)
        id1 = Int64(topology.angleIndList[k,1])
        id2 = Int64(topology.angleIndList[k,3])
        eligible[id1,id2] = false
        eligible[id2,id1] = false
end

for k in 1:size(topology.angleIndList,1)
        id1 = Int64(topology.angleIndList[k,1])
        id2 = Int64(topology.angleIndList[k,3])
        eligible[id1,id2] = false
        eligible[id2,id1] = false
end


neighbor_finder = DistanceNeighborFinder(
    eligible=eligible,
    n_steps=10,
    dist_cutoff=1.5u"nm",
)

cutoff = DistanceCutoff(1.2u"nm")
pairwise_inters = (LennardJones(use_neighbors=true, cutoff=cutoff),)

sys = System(
    atoms=finalAtoms,
    coords=coords,
    boundary=boundary,
    velocities=velocities,
    pairwise_inters=pairwise_inters,
    specific_inter_lists=specific_inter_lists,
    neighbor_finder=neighbor_finder,
    loggers=(
        temp=TemperatureLogger(10),
        coords=CoordinatesLogger(10),
        energy=TotalEnergyLogger(10),
        #writer=StructureWriter(10, "sim_diatomic_b.xyz"),
        ),
)

simulator = VelocityVerlet(
    dt=0.001u"ps",
    coupling=AndersenThermostat(temp, 1.0u"ps"),
)
simulate!(sys, simulator, 20_000)

n_bonds_tot = size(topology.bondIndList,1)

#fig = Figure(size = (1920, 1080))

#This is for plotting with specific colors
colors = []
markersizes = []
baseMarkerSize = 0.04
for l = 1:n_atoms
        element = keys(filter(p -> p.second[2] == Masses[l], elementTypeDict))
        current_color = (atomPlotParams[first(element)][2],atomPlotParams[first(element)][3],atomPlotParams[first(element)][4])
        current_markersize = atomPlotParams[first(element)][1]
        push!(colors,RGB(current_color[1],current_color[2],current_color[3]))
        push!(markersizes,baseMarkerSize*current_markersize)
end

# ax = Axis3(fig[1, 1], 
#     azimuth = π/4,       # Rotate 45 degrees
#     elevation = π/6,     # Elevate 30 degrees
#     viewmode = :fit)     # Prevent resizing during orientation changes

visualize(
    sys.loggers.coords,
    boundary,
    "Acrylic_Methacrylate_Polymers_b.mp4";
    connections=[(Int64(topology.bondIndList[j,1]),Int64(topology.bondIndList[j,2])) for j in 1:n_bonds_tot],
    markersize = markersizes,
    color = colors,
    linewidth = 3.0,
)