using Profile, PProf

include("generateFragment.jl")
include("manipulateFragment.jl")
include("plotStructure.jl")
include("topology.jl")

include("geomUtils.jl")
include("AtomParameters.jl")
include("inputStructures.jl")


ff, fields, AtomTypes, BondTypes, AngleTypes, TorsionTypes, NonBondedTypes = readFFFile("gaff2.xml");

@profile readFFFile("gaff2.xml")
pprof(;webport=58699)