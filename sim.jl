using StatsBase
# 需要单位矩阵符号I
using LinearAlgebra

# 整数转二进制字符串（兼容所有Julia版本）
function bin(x::Integer)
	s = ""
	if x == 0
		return "0"
	end
	while x > 0
		s = string(x % 2) * s
		x ÷= 2
	end
	return s
end
# 两个矩阵的张量积（Kronecker积）
function tensor_product(A::AbstractMatrix, B::AbstractMatrix)
	m, n = size(A)
	p, q = size(B)
	result = zeros(eltype(A), m*p, n*q)
	for i in 1:m, j in 1:n
		result[(i-1)*p+1:i*p, (j-1)*q+1:j*q] .= A[i,j] * B
	end
	return result
end


mutable struct quantaSys
	n::Int                      # 比特数
	state::Vector{ComplexF64}   # 2^n 维复数向量，表示叠加态
	gate_toApply::Union{Nothing, Matrix{ComplexF64}} # 要左乘的量子门
end

# 构造函数
function quantaSys(n::Int)
	state = zeros(ComplexF64, 2^n)
	state[1] = 1.0 + 0im  # 默认初始化为 |0...0⟩ 态
	return quantaSys(n, state, nothing)
end

# 设置要左乘的量子门，并进行幺正性检验
function setGate(qs::quantaSys, gate::Matrix{ComplexF64})
	dim = 2^qs.n
	if size(gate, 1) != dim || size(gate, 2) != dim
		println("Gate size mismatch: expected $dim x $dim matrix.")
		return 0
	end
	# 幺正性检验：U * U^† = I
	I = Matrix{ComplexF64}(I, dim, dim)
	if norm(gate * gate' - I) < 1e-8
		qs.gate_toApply = gate
		return 1
	else
		println("Gate is not unitary.")
		return 0
	end
end

# 检查概率幅模平方之和是否为1
function checkValid(qs::quantaSys)
	s = sum(abs2, qs.state)
	if abs(s - 1.0) > 1e-8
		error("Invalid quantum state: ∑|amplitude|^2 = $s ≠ 1")
	end
end

# 应用 gate_toApply 到 state
function applyGate(qs::quantaSys)
	if qs.gate_toApply === nothing
		println("No gate to apply.")
		return
	end
	qs.state = qs.gate_toApply * qs.state
end

# 对第i个比特应用X门
function apply_X(qs::quantaSys, i::Int)
	n = qs.n
	if i < 0 || i >= n
		error("Qubit index out of range: $i (should be 0 <= i < $n)")
	end
	k = i
	j = n-k-1
	I1 = Matrix{ComplexF64}(I, 2^k, 2^k)
	X = ComplexF64[0 1; 1 0]
	I2 = Matrix{ComplexF64}(I, 2^j, 2^j)
	gate = I1
	gate = tensor_product(gate, X)
	gate = tensor_product(gate, I2)
	qs.gate_toApply = gate
	applyGate(qs)
end

# 对第i个比特应用Y门
function apply_Y(qs::quantaSys, i::Int)
	n = qs.n
	if i < 0 || i >= n
		error("Qubit index out of range: $i (should be 0 <= i < $n)")
	end
	k = i
	j = n-k-1
	I1 = Matrix{ComplexF64}(I, 2^k, 2^k)
	Y = ComplexF64[0 -im; im 0]
	I2 = Matrix{ComplexF64}(I, 2^j, 2^j)
	gate = I1
	gate = tensor_product(gate, Y)
	gate = tensor_product(gate, I2)
	qs.gate_toApply = gate
	applyGate(qs)
end

# 对第i个比特应用Z门
function apply_Z(qs::quantaSys, i::Int)
	n = qs.n
	if i < 0 || i >= n
		error("Qubit index out of range: $i (should be 0 <= i < $n)")
	end
	k = i
	j = n-k-1
	I1 = Matrix{ComplexF64}(I, 2^k, 2^k)
	Z = ComplexF64[1 0; 0 -1]
	I2 = Matrix{ComplexF64}(I, 2^j, 2^j)
	gate = I1
	gate = tensor_product(gate, Z)
	gate = tensor_product(gate, I2)
	qs.gate_toApply = gate
	applyGate(qs)
end

# 对第i个比特应用H门
function apply_H(qs::quantaSys, i::Int)
	n = qs.n
	if i < 0 || i >= n
		error("Qubit index out of range: $i (should be 0 <= i < $n)")
	end
	k = i
	j = n-k-1
	I1 = Matrix{ComplexF64}(I, 2^k, 2^k)
	H = ComplexF64[1 1; 1 -1] / sqrt(2)
	I2 = Matrix{ComplexF64}(I, 2^j, 2^j)
	gate = I1
	gate = tensor_product(gate, H)
	gate = tensor_product(gate, I2)
	qs.gate_toApply = gate
	applyGate(qs)
end

# 对第i个比特应用随机幺正门
function apply_random(qs::quantaSys, i::Int)
	n = qs.n
	if i < 0 || i >= n
		error("Qubit index out of range: $i (should be 0 <= i < $n)")
	end
	# 随机生成2x2幺正矩阵（用QR分解法）
	A = randn(ComplexF64, 2, 2)
	Q, R = qr(A)
	U = Matrix(Q)
	# 构造张量积门
	k = i
	j = n-k-1
	I1 = Matrix{ComplexF64}(I, 2^k, 2^k)
	I2 = Matrix{ComplexF64}(I, 2^j, 2^j)
	gate = tensor_product(tensor_product(I1, U), I2)
	qs.gate_toApply = gate
	applyGate(qs)
end

# 对第i和第i+1个比特应用CNOT门
function apply_CNOT(qs::quantaSys, i::Int)
	n = qs.n
	if i < 0 || i+1 >= n
		error("Qubit index out of range: $i (should be 0 <= i < $n-1)")
	end
	k = i
	j = n-k-2
	I1 = Matrix{ComplexF64}(I, 2^k, 2^k)
	CNOT = ComplexF64[
		1 0 0 0;
		0 1 0 0;
		0 0 0 1;
		0 0 1 0
	]
	I2 = Matrix{ComplexF64}(I, 2^j, 2^j)
	gate = I1
	gate = tensor_product(gate, CNOT)
	gate = tensor_product(gate, I2)
	qs.gate_toApply = gate
	applyGate(qs)
end

# 展示量子态的非零概率幅
function showstates(qs::quantaSys)
	n = qs.n
	for i in 0:(2^n-1)
		amp = qs.state[i+1]
		if abs(amp) > 1e-12
			binstr = lpad(bin(i), n, '0')
			println("|$binstr>: $amp")
		end
	end
end

# 单次测量，返回测得的基态编号（0~2^n-1），并坍缩态
function measure(qs::quantaSys)
	probs = abs2.(qs.state)
	idx = sample(1:length(probs), Weights(probs))
	newstate = zeros(ComplexF64, length(qs.state))
	newstate[idx] = 1.0 + 0im
	qs.state = newstate
	return idx - 1
end

# 多次测量，返回每个基态出现次数的字典，不坍缩原始态
function measure_many(qs::quantaSys, shots::Int)
	probs = abs2.(qs.state)
	results = sample(1:length(probs), Weights(probs), shots)
	counts = Dict{Int, Int}()
	for idx in results
		key = idx - 1
		counts[key] = get(counts, key, 0) + 1
	end
	return counts
end

# 对第i个比特进行测量，返回0或1，并坍缩态
function measure_qubit!(qs::quantaSys, i::Int)
	n = qs.n
	if i < 0 || i >= n
		error("Qubit index out of range: $i (should be 0 <= i < $n)")
	end
	probs = abs2.(qs.state)
	p0 = 0.0
	p1 = 0.0
	for idx in 0:(2^n-1)
		bit = (idx >> (n-i-1)) & 1  # 高位为0
		if bit == 0
			p0 += probs[idx+1]
		else
			p1 += probs[idx+1]
		end
	end
	result = sample([0,1], Weights([p0,p1]))
	# 坍缩态
	newstate = zeros(ComplexF64, 2^n)
	norm = 0.0
	for idx in 0:(2^n-1)
		bit = (idx >> (n-i-1)) & 1
		if bit == result
			newstate[idx+1] = qs.state[idx+1]
			norm += abs2(newstate[idx+1])
		end
	end
	if norm > 0
		newstate ./= sqrt(norm)
	end
	qs.state = newstate
	return result
end

# 对第i个比特进行多次测量，返回0/1出现次数，不改变态
function measure_qubit_many(qs::quantaSys, i::Int, shots::Int)
	n = qs.n
	if i < 0 || i >= n
		error("Qubit index out of range: $i (should be 0 <= i < $n)")
	end
	probs = abs2.(qs.state)
	p0 = 0.0
	p1 = 0.0
	for idx in 0:(2^n-1)
		bit = (idx >> (n-i-1)) & 1
		if bit == 0
			p0 += probs[idx+1]
		else
			p1 += probs[idx+1]
		end
	end
	results = sample([0,1], Weights([p0,p1]), shots)
	counts = Dict(0 => 0, 1 => 0)
	for r in results
		counts[r] += 1
	end
	return counts
end

# 任意控制位和目标位的CNOT门
function apply_CNOT_general!(qs::quantaSys, control::Int, target::Int)
	n = qs.n
	if control < 0 || control >= n || target < 0 || target >= n || control == target
		error("Invalid control/target index: control=$control, target=$target")
	end
	dim = 2^n
	gate = zeros(ComplexF64, dim, dim)
	for idx in 0:(dim-1)
		# 取二进制表示
		ctrl_bit = (idx >> (n-control-1)) & 1
		tgt_bit = (idx >> (n-target-1)) & 1
		if ctrl_bit == 1
			# 翻转目标位
			new_idx = idx ⊻ (1 << (n-target-1))
			gate[new_idx+1, idx+1] = 1.0
		else
			gate[idx+1, idx+1] = 1.0
		end
	end
	qs.gate_toApply = gate
	applyGate(qs)
end

# 默认Toffoli门：i,i+1为控制，i+2为目标
function apply_toffoli(qs::quantaSys, i::Int)
	n = qs.n
	if i < 0 || i+2 >= n
		error("Toffoli index out of range: $i (should be 0 <= i < $n-2)")
	end
	c1 = i
	c2 = i+1
	t = i+2
	apply_toffoli_general!(qs, c1, c2, t)
end

# 通用Toffoli门：c1,c2为控制，t为目标
function apply_toffoli_general!(qs::quantaSys, c1::Int, c2::Int, t::Int)
	n = qs.n
	if c1 < 0 || c1 >= n || c2 < 0 || c2 >= n || t < 0 || t >= n || length(Set([c1,c2,t])) != 3
		error("Invalid Toffoli indices: c1=$c1, c2=$c2, t=$t")
	end
	dim = 2^n
	gate = zeros(ComplexF64, dim, dim)
	for idx in 0:(dim-1)
		bit_c1 = (idx >> (n-c1-1)) & 1
		bit_c2 = (idx >> (n-c2-1)) & 1
		bit_t  = (idx >> (n-t-1)) & 1
		if bit_c1 == 1 && bit_c2 == 1
			# 翻转目标位
			new_idx = idx ⊻ (1 << (n-t-1))
			gate[new_idx+1, idx+1] = 1.0
		else
			gate[idx+1, idx+1] = 1.0
		end
	end
	qs.gate_toApply = gate
	applyGate(qs)
end

# 展示当前 gate_toApply 矩阵
function showgate(qs::quantaSys)
	if qs.gate_toApply === nothing
		println("gate_toApply is nothing.")
	else
		println("gate_toApply:")
		mat = qs.gate_toApply
		for row in 1:size(mat,1)
			line = ""
			for col in 1:size(mat,2)
				line *= string(mat[row, col]) * "\t"
			end
			println(line)
		end
	end
end

# 叹号版本：会修改量子态的函数别名
apply_H!(qs::quantaSys, i::Int) = apply_H(qs, i)
apply_X!(qs::quantaSys, i::Int) = apply_X(qs, i)
apply_Y!(qs::quantaSys, i::Int) = apply_Y(qs, i)
apply_Z!(qs::quantaSys, i::Int) = apply_Z(qs, i)
apply_random!(qs::quantaSys, i::Int) = apply_random(qs, i)
apply_CNOT!(qs::quantaSys, i::Int) = apply_CNOT(qs, i)
applyGate!(qs::quantaSys) = applyGate(qs)
measure!(qs::quantaSys) = measure(qs)