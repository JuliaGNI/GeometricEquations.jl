using GeometricEquations
using Test

@testset "$(rpad("Precompilation in a downstream @compile_workload", 80))" begin
    mktempdir() do tmp
        pkg_dir = joinpath(tmp, "PrecompileTestPkg")
        mkpath(joinpath(pkg_dir, "src"))

        write(joinpath(pkg_dir, "Project.toml"), """
        name = "PrecompileTestPkg"
        uuid = "c2c7b1e0-8f4d-4d6e-9b1c-3f4a5d6e7f80"
        version = "0.1.0"

        [deps]
        GeometricEquations = "c85262ba-a08a-430a-b926-d29770767bf2"
        PrecompileTools = "aea7be01-6a6a-4083-8856-8a6e6704d82a"
        """)

        write(
            joinpath(pkg_dir, "src", "PrecompileTestPkg.jl"), """
      module PrecompileTestPkg
      using GeometricEquations
      using PrecompileTools: @setup_workload, @compile_workload

      const WORKLOAD_RAN = Ref(false)

      function _v!(v, t, q, params)
          v .= q
          nothing
      end

      @setup_workload begin
          ode = ODE(_v!)
          ics = (q = [1.0, 2.0],)
          ens_ics = [(q = [1.0, 2.0],), (q = [3.0, 4.0],)]
          @compile_workload begin
              prob = EquationProblem(ode, (0.0, 1.0), 0.1, ics)
              ens = EnsembleProblem(ode, (0.0, 1.0), 0.1, ens_ics)
              @assert prob isa ODEProblem
              @assert ens isa ODEEnsemble
              @assert equtype(prob) === ODE
              @assert equtype(ens) === ODE
              WORKLOAD_RAN[] = true
          end
      end

      make_problem() = EquationProblem(ODE(_v!), (0.0, 1.0), 0.1, (q = [1.0, 2.0],))
      function make_ensemble()
          EnsembleProblem(ODE(_v!), (0.0, 1.0), 0.1, [(q = [1.0, 2.0],), (q = [3.0, 4.0],)])
      end
      end
      """)

        depot = joinpath(tmp, "depot")
        sep = Sys.iswindows() ? ";" : ":"
        env = copy(ENV)
        env["JULIA_DEPOT_PATH"] = join([depot; DEPOT_PATH], sep)
        env["JULIA_LOAD_PATH"] = join(["@", pkg_dir, "@stdlib"], sep)

        script = """
        using PrecompileTestPkg
        using GeometricEquations
        prob = PrecompileTestPkg.make_problem()
        ens = PrecompileTestPkg.make_ensemble()
        println(PrecompileTestPkg.WORKLOAD_RAN[], ",", equtype(prob) === ODE, ",", equtype(ens) === ODE)
        """

        cmd = addenv(
            `$(Base.julia_cmd()) --startup-file=no --compiled-modules=yes --project=$(Base.active_project()) -e $script`,
            env)
        out = IOBuffer()
        err = IOBuffer()
        proc = run(pipeline(cmd; stdout = out, stderr = err); wait = false)
        wait(proc)

        stdout_str = String(take!(out))
        stderr_str = String(take!(err))

        @test success(proc) || (println(stderr, stderr_str); false)
        @test strip(stdout_str) == "true,true,true"

        compiled_dir = joinpath(depot, "compiled")
        ji_files = String[]
        if isdir(compiled_dir)
            for (root, _, files) in walkdir(compiled_dir)
                for f in files
                    endswith(f, ".ji") && push!(ji_files, joinpath(root, f))
                end
            end
        end
        @test any(f -> occursin("PrecompileTestPkg", f), ji_files)
    end
end
