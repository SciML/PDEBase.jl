# The corpus pin of the two PDESystemLibrary gates: 427 systems in 0.1.10, plus the systems
# each later release adds. A system missing from this list fails the count.
const LIBRARY_ADDITIONS = [
    v"0.1.11" => [:trans_sin],
    v"0.1.12" => [:advdom_gaussian, :heat_1d_robin, :heat_2d_meshdomain, :laplace_2d_mixed],
    v"0.1.13" => [:heat_3d],
]

function check_library_corpus(library)
    names = getproperty.(library, :name)
    added = mapreduce(last, vcat, LIBRARY_ADDITIONS)
    @test count(!in(added), names) == 427
    for (release, systems) in LIBRARY_ADDITIONS
        @test all(n -> (n in names) == (pkgversion(PDESystemLibrary) >= release), systems)
    end
    @test allunique(names)
    return nothing
end

ismeshsystem(sys) = any(p -> p.domain isa PDEBase.MeshDomain, sys.domain)
