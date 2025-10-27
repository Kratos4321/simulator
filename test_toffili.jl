include("sim.jl")

open("simple_and_complex_toffili.txt", "w") do io
	redirect_stdout(io) do
        println("=== Toffoli门测试：默认版本 ===")
        qs1 = quantaSys(3)
        # 制备 |110> 态
        apply_X!(qs1, 0)
        apply_X!(qs1, 1)
        println("初始态（|110>）:")
        showstates(qs1)

        # 应用默认Toffoli门（0,1控制，2目标）
        apply_toffoli(qs1, 0)
        println("应用Toffoli门后态:")
        showstates(qs1)

        println("\n=== Toffoli门测试：通用版本 ===")
        qs2 = quantaSys(4)
        # 制备 |1011> 态
        apply_X!(qs2, 0)
        apply_X!(qs2, 2)
        apply_X!(qs2, 3)
        println("初始态（|1011>）:")
        showstates(qs2)

        # 应用通用Toffoli门（0,2控制，3目标）
        apply_toffoli_general!(qs2, 0, 2, 3)
        println("应用通用Toffoli门后态:")
        showstates(qs2)

        # 可测量验证
        println("测量结果（默认Toffoli）: ", measure!(qs1))
        println("测量结果（通用Toffoli）: ", measure!(qs2))
    end
end