include("sim.jl")

open("Quantum_Teleportation.txt", "w") do io
	redirect_stdout(io) do
        # 量子隐形传态线路
        # 三比特：q0(待传态), q1(中间), q2(目标)
        qs = quantaSys(3)

        println("初始态：")
        showstates(qs)

        # q0为 |ψ> = α|0> + β|1>
        apply_random!(qs, 0)  # q0: random态
        println("\n初始化后：")
        showstates(qs)

        # 生成纠缠对：q1-q2
        apply_H!(qs, 1)      # q1: Hadamard
        apply_CNOT!(qs, 1)   # CNOT: q1控制, q2目标
        println("\n纠缠对生成后：")
        showstates(qs)

        # 传态操作：q0-q1做CNOT, q0做Hadamard
        apply_CNOT!(qs, 0)   # CNOT: q0控制, q1目标
        apply_H!(qs, 0)      # q0: Hadamard
        println("\n传态操作后：")
        showstates(qs)

        # 测量q0, q1
        m0 = measure_qubit!(qs, 0)
        m1 = measure_qubit!(qs, 1)
        println("\n测量结果：q0=$m0, q1=$m1")
        showstates(qs)

        # 经典比特校正（根据测量结果对q2做X/Z门）
        if m1 == 1
            apply_X!(qs, 2)
        end
        if m0 == 1
            apply_Z!(qs, 2)
            showgate(qs)
        end
        println("\n校正后：")
        showstates(qs)

        println("\n隐形传态完成，q2为目标比特态！")
	end
end

