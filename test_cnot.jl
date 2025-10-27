include("sim.jl")


open("CrossBitCNOT.txt", "w") do io
	redirect_stdout(io) do
        # 创建3比特量子系统，初始为|000>
        qs = quantaSys(3)
        println("初始态：")
        showstates(qs)

        # 对第2比特施加Hadamard门，制备叠加态
        apply_H!(qs, 2)
        println("H(2)后态：")
        showstates(qs)

        # 对0、1比特分别施加CNOT门，控制位均为2
        apply_CNOT_general!(qs, 2, 0)
        println("CNOT(2->0)后态：")
        showstates(qs)

        apply_CNOT_general!(qs, 2, 1)
        println("CNOT(2->1)后态：")
        showstates(qs)

        # 测量所有比特
        result = measure!(qs)
        println("测量结果（基态编号）：$result")
        binstr = lpad(bin(result), 3, '0')
        println("测量得到的比特串：$binstr")
    end
end