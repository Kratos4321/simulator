
include("sim.jl")

open("output.txt", "w") do io
	redirect_stdout(io) do
		for round in 1:5
			println("\n===== 第 $round 轮 =====")
			qs = quantaSys(3)
			println("初始态：")
			showstates(qs)
			apply_H!(qs, 0)
			println("\nH门在0后：")
			showstates(qs)
			apply_H!(qs, 1)
			println("\nH门在1后：")
			showstates(qs)
			#apply_CNOT!(qs, 0)
			#println("\nCNOT门后：")
			#showstates(qs)
			if round < 5
				result = measure!(qs)
				println("\n单次测量结果：|$(lpad(bin(result), qs.n, '0'))>")
			end
			results = measure_many(qs, 10000)
			println("\n多次测量统计：")
			for (state, count) in sort(collect(results), by=x->-x[2])
				binstr = lpad(bin(state), qs.n, '0')
				println("|$binstr>: $count")
			end
		end
	end
end

