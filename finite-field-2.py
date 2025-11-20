import itertools
import random
from pu import PU
mode = "M" #"matrix"
mode = "PU" # projective unitary; over F_2 it's the same as "orthogonal"
mode = "GL" #"invertible"

p = 3 # as in the finite field F_p
p = 7
p = 2

n=5
n=2
n=4 # matrix dimension
n=3
n=2

alphabetSize = 2 # not used as a variable in the script yet

def mylog(k):
	if k == 1:
		return 0
	return mylog(k/p)+1


"""
Cardinality of PU(n,q) before modding out
n\q | 2 | 3    | 3, modded out
2   | 2 | 16   | 8 
3   | 6 | 48   | 24
4   |48 | 2304 | 1152
5   |huge
	
	At https://arxiv.org/abs/1101.3764 they consider quantum computing over finite fields, but they use arbitrary invertible matrices instead of orthogonal/unitary ones	
"""

def multiplyF4(u,v):
	if u == [0,0] or v == [0,0]:
		return [0,0]
	if u == [0,1]:
		return v
	if v == [0,1]:
		return u	
	if u == [1,0]: # x
		if v == [1,0]:
			return [1,1] # x^2 = x+1
		if v == [1,1]:
			return [0,1] # x(x+1) = 1
	if v == [1,0]: # x
		if u == [1,1]:
			return [0,1] # x(x+1) = 1
	if u == [1,1]:
		if v == [1,1]:
			return [1,0] # (x+1)^2 = x

for a in [
	[[0,0],[0,0],[0,0]],
	[[0,0],[0,1],[0,0]],
	[[0,0],[1,0],[0,0]],
	[[0,0],[1,1],[0,0]],
	[[0,1],[0,0],[0,0]],
	[[0,1],[0,1],[0,1]],
	[[0,1],[1,0],[1,0]],
	[[0,1],[1,1],[1,1]],
	[[1,0],[0,0],[0,0]],
	[[1,0],[0,1],[1,0]],
	[[1,0],[1,0],[1,1]],
	[[1,0],[1,1],[0,1]],
	[[1,1],[0,0],[0,0]],
	[[1,1],[0,1],[1,1]],
	[[1,1],[1,0],[0,1]],
	[[1,1],[1,1],[1,0]],
]:
	assert(multiplyF4(a[0],a[1]) == a[2])

"""
Order:
M <= GL <= O

There are also the following modes:
must start in e_1, end in e_2			"crypto"; most relevant for "quantum locks"
must start in e_1, end in e_2 or e_1	"semiclassical"; most similar to classical automatic complexity
may start and end anywhere				"ordinary"
"""

def get_idenF4(n):
	I= [
		[[0,0] for i in range(n)]
		for j in range(n)
	]
	for i in range(n):
		I[i][i] = [0,1]
	return I

def get_iden_class(n): #F4 etc.
	idclass = []
	for i in range(1, p):
		I= [
			[[0,0] for i in range(n)]
			for j in range(n)
		]
		for i in range(n):
			I[i][i] = [0,2] # 0x + 2
		idclass += [I]
	return idclass

def get_iden(n):
	I= [
		[0 for i in range(n)]
		for j in range(n)
	]
	for i in range(n):
		I[i][i] = 1
	return I

iden = get_iden(n)

def get_iden2(n):
	I= [
		[0 for i in range(n)]
		for j in range(n)
	]
	for i in range(n):
		I[i][i] = 2
	return I

iden2 = get_iden2(n)

def get_e1(n):
	x = [0 for t in range(n)]
	x[0] = 1
	return x

def get_e1F4(n):
	x = [[0,0] for t in range(n)]
	x[0] = [0,1]
	return x

e1 = get_e1(n)

def get_e2(n):
	x = [[0] for t in range(n)]
	x[1] = [1]
	return x

def get_e2k(n,k):
	x = [[0] for t in range(n)]
	x[1] = [k]
	return x

def get_e2class(n):
	return [
		get_e2k(n,k) for k in range(1,p)
	]

def get_e2F4(n):
	x = [[[0,0]] for t in range(n)]
	x[1] = [[0,1]]
	return x

e2 = get_e2(n)

def get_e2p(n): # alternative accept state when p>2
	x = [[0] for t in range(n)]
	x[1] = [2]
	return x

def get_e2pF4(n): # alternative accept states when the field is not just F_2
	# return e_2, x e_2, (x+1)e_2
	#should rewrite the e2p business to be an array anyway
	x = [[0] for t in range(n)]
	x[1] = [2]
	return x


e2p = get_e2p

def matrixify(v):
	return [
		[
			v[i]
		] for i in range(len(v))
	]

def unMatrixify(v):
	return [
			v[i][0] for i in range(len(v))
	]


def addMat(x,y):
	return [[
		((x[i][j]) + (y[i][j])) % p
		for i in range(len(x))
	] for j in range(len(y))]

def addVec(x,y):
	return [
		[
			(
				(x[i][0])
				+
				(y[i][0])
			) % p
		] for i in range(len(x))
	]

def negVec(x):
	if p >= 3:
		return [
				(
					(p-1)*x[i]
				) % p
			for i in range(len(x))
		]
	if p == 2:
		return x

def span(path):
	#remove duplicates:
	path2 = []
	for x in path:
		if not x in path2:
			path2 += [x]
	path = path2
	#translate to the origin
	path2 = []
	for x in path:
		path2 += [
			unMatrixify(
				addVec(
					matrixify(x),
					matrixify(negVec(path[0]))
				)
			)
		]
	path = path2
	moreToGo = True
	while moreToGo:
		progress = False
		for x in path:
			for y in path:
				s = unMatrixify(addVec(matrixify(x),matrixify(y)))
				if not s in path:
					path += [s]
					progress= True
		if not progress:
			moreToGo = False
	return path

def bluePath(A,B,word):
	AB = [A,B]
	path = []
	latest = e1
	path += [latest]
	for i in range(len(word)):
		#print("\n",latest)
		latest = unMatrixify(mulv(
				AB[word[i]],
				latest
			))
		path += [latest]
	return path

def mul(A,B):
	return [
		[
			sum(
				[
					A[k][i] * B[j][k] for k in range(n)
				]
			) % p for i in range(n)
		] for j in range(n)
	]


def mulv(B,x):
	return [
		[
			sum(
				[
					x[k] * B[j][k] for k in range(n)
				]
			) % p
		] for j in range(n)
	]

# n=5
# p=7
#
# iastate = [
#     [
#         [0,0,1,0,0],
#         [0,1,0,0,0],
#         [1,0,0,0,0],
#         [0,0,0,0,1],
#         [0,0,0,1,0]
#     ],
#     [
#         [0,0,0,1,0],
#         [0,1,0,0,0],
#         [0,0,1,0,0],
#         [1,0,0,0,0],
#         [0,0,0,0,1]
#     ],
#     [
#         [0,1,0,0,0],
#         [1,0,0,0,0],
#         [0,0,1,0,0],
#         [0,0,0,1,0],
#         [0,0,0,0,1]
#     ]
# ]
#
# print("A",
#     mulv(
#         iastate[0],
#         [1,0,0,0,0]
#     )
# )
# print("This seems to work:")
# print("BC",
#     mulv(
#         iastate[2],
#         unMatrixify(
#             mulv(
#                 iastate[1],
#                 [1,0,0,0,0]
#             )
#         )
#     )
# )
# print("AC",
#     mulv(
#         iastate[2],
#         unMatrixify(
#             mulv(
#                 iastate[0],
#                 [1,0,0,0,0]
#             )
#         )
#     )
# )
# print("AB",
#     mulv(
#         iastate[1],
#         unMatrixify(
#             mulv(
#                 iastate[0],
#                 [1,0,0,0,0]
#             )
#         )
#     )
# )
# print("But...")
# print("AB+AC+BC",
#     addMat(
#         addMat(
#             mul(iastate[1],iastate[0]),
#             mul(iastate[2],iastate[0])
#         ),
#         mul(iastate[2],iastate[1])
#     )
# )
# print (
#     mulv(
#         addMat(
#             addMat(
#                 mul(iastate[1],iastate[0]),
#                 mul(iastate[2],iastate[0])
#             ),
#             mul(iastate[2],iastate[1])
#         ),
#         [1,0,0,0,0]
#     )
# )
# # print (
# #     mulv(
# #         addMat(
# #             addMat(
# #                 mul(iastate[0],iastate[1]),
# #                 mul(iastate[0],iastate[2])
# #             ),
# #             mul(iastate[1],iastate[2])
# #         ),
# #         [1,0,0,0,0]
# #     )
# # )
# exit()

Id = get_iden(n)#[[1, 0, 0], [0, 1, 0], [0, 0, 1]]
Id2 = [[1, 0, 0], [0, 0, 1], [0, 1, 0]]
M = [[0,0,1],[0,1,0],[1,1,0]]
M2= [[0,0,1],[0,1,0],[0,1,0]]

def invertible(A):
	P = A
	for pow in range(1,p**n):# not sure if 2**n is the right bound, but it is for n=3,4
		if P == iden:
			return True
		if p == 3 and P == iden2:
			return True
		P = mul(A,P)
	return False

# print(invertible(M),invertible(M2))
# raise SystemExit







# print(mulv(M,[0,1,0]))
# raise SystemExit

def equivalent(u,v):
	return any(
		[
			all(
				[
					((k*u[i]) % p == (v[i]) % p)
					for i in range(0,len(u))
				]
			)
			for k in range(1,p)
		]
	)

def equivalentToMemberOfList(u,L):
	for v in L:
		if equivalent(u,v):
			#print(u,"~",v)
			return True
	return False

def allReachable(A,B):
	reachable = [e1]
	reachableClasses = [e1]
	allDone = False
	while not allDone:
		nothingNew = True
		for v in reachable:
			# print("A:",A)
			# print("v:",v)
			# #print(unMatrixify(v))
			# print(matrixify(v))
			test = mulv(A,v)
			# print(mulv(A,v))
			va = unMatrixify(test)
			vb = unMatrixify(mulv(B,v))
			if not va in reachable:
				if not equivalentToMemberOfList(va,reachable):
					reachableClasses += [va]
				reachable += [va]
				nothingNew = False
			if not vb in reachable:
				if not equivalentToMemberOfList(vb,reachable):
					reachableClasses += [vb]
				reachable += [vb]
				#print("reachable",reachable)
				nothingNew = False
		if nothingNew:
			allDone = True
	#print("Reachable:",reachableClasses, "for A,B=",A,B) # should show equivalence classes
	return (len(reachable) == p**n - 1)

def prod(AB,word): # where AB = [A,B]
	if len(word) == 0:
		return iden
	if len(word) == 1:
		return AB[word[0]]
	if len(word) >= 2:
		return mul(
			prod(AB,word[0:len(word)-1]),
			AB[word[len(word)-1]]
		)

def transpose(A):
	return [
		[A[i][j] for i in range(n)]
		for j in range(n)
	]

def orthogonal(A):
	n = len(A)
	return (
		(
			mul(A,transpose(A)) == iden
		) or
		(
			p == 3 and mul(A,transpose(A)) == iden2
		)
	)

# print(M,transpose(M))
# raise SystemExit

def PUcomplexityOf(word,n,p):
	print("\n\nWORD:",word)
	bestDim = n + 1 # really, infinity
	wasReachable = False
	for A in PU[n-2][p-2]:
		#print(A)
		if n == 4:
			print(A,word)
		for B in PU[n-2][p-2]:
			#print(A,B)
			x = e1
			# y = e2
			# if p>2:
			# 	yp = e2p
			# else:
			# 	yp = e2
			#print(x,y)
			yclass = get_e2class(n)
			AB = [A,B]
			D = prod(AB, word)
			if mulv(
				D,x
			) in yclass:#[y,yp]:#[y,yp] is the projective accept state
				Cs = [prod(AB, z) for z in itertools.product((0,1), repeat=len(word)) if z != word]
				if all([not mulv(C,x) in yclass for C in Cs]):
					#print(y,yp)
					path = bluePath(A,B,word)
					dim = mylog(len(span(path)))
					#if p == 3:
					#	dim = mylog(len(span(path))) - 1
					#	dimVec
					dimVec = mylog(len(span(path + [[0 for i in range(n)]])))
					reachable = allReachable(A,B)
					if dim < bestDim or (dim == bestDim and (reachable and not wasReachable)):
						bestDim = dim
						print("\nThe complexity of", word, " is at most ",mode,n,"(F_",p,") as witnessed by:")
						#print("\nThe complexity of", word, " is at most O_",n,"(F_2) as witnessed by:")
						print(A,B)
						print("with the path",path)
						print("which has affine dimension",dim,"(",len(span(path)),span(path),") and regular dimension",dimVec)
						print("All reachable: ",reachable)
						wasReachable = reachable
						# for C in Cs:
						# 	print("\t",mulv(C,x))
						#if dim <= n-1:
						#	return True
			# else:
			# 	print(mulv(D,x),"was not equal to",y,yp)
#print("\n\t\tThe complexity of", word, " is NOT at most ",mode,n,"(F_2)")

def complexityOf(word):
	print("\n\nWORD:",word)
	bestDim = n + 1 # really, infinity
	wasReachable = False
	for a in itertools.product(
		(i for i in range(p)),
		repeat=n*n
	):
		if (mode == "GL" or mode == "PU") and all(a[i] == 0 for i in range(n)):
			continue
		if hash(a) % 1000 == 0:
			print(a)
		A = [[] for i in range(n)]
		for i in range(n):
			A[i] = [a[n*i+j] for j in range(n)]
		if ((mode != "GL") or invertible(A)) and ((mode != "PU") or orthogonal(A)):
		#if orthogonal(A):
			#print(A,"is orthogonal")
			for b in itertools.product(
				(i for i in range(p)),
				repeat=n*n
			):
				# if hash(b) % 10000 == 0:
				# 	print(b)
				B = [[] for i in range(n)]
				for i in range(n):
					B[i] = [b[n*i+j] for j in range(n)]
				#now we have A and B
				if ((mode != "GL") or invertible(B)) and ((mode != "PU") or orthogonal(B)):
				#if orthogonal(B):
					x = e1
					# y = e2
					# if p>2:
					# 	yp = e2p
					# else:
					# 	yp = e2
					yclass = get_e2class(n) #[y,yp]
					#print(x,y)
					AB = [A,B]
					D = prod(AB, word)
					if mulv(
						D,x
					) in yclass:#[y,yp]:#[y,yp] is the projective accept state
						Cs = [prod(AB, z) for z in itertools.product((0,1), repeat=len(word)) if z != word]
						if all([not mulv(C,x) in yclass for C in Cs]):
							path = bluePath(A,B,word)
							dim = mylog(len(span(path)))
							#if p == 3:
							#	dim = mylog(len(span(path))) - 1
							#	dimVec
							dimVec = mylog(len(span(path + [[0 for i in range(n)]])))
							reachable = allReachable(A,B)
							if dim < bestDim or (dim == bestDim and (reachable and not wasReachable)):
								bestDim = dim
								print("\nThe complexity of", word, " is at most ",mode,n,"(F_",p,") as witnessed by:")
								#print("\nThe complexity of", word, " is at most O_",n,"(F_2) as witnessed by:")
								print(A,B)
								print("with the path",path)
								print("which has affine dimension",dim,"(",len(span(path)),span(path),") and regular dimension",dimVec)
								print("All reachable: ",reachable)
								wasReachable = reachable
								# for C in Cs:
								# 	print("\t",mulv(C,x))
								#if dim <= n-1:
								#	return True
	#print("\n\t\tThe complexity of", word, " is NOT at most ",mode,n,"(F_2)")

def listPU(n):
	count = 0
	for a in itertools.product(
		(i for i in range(p)),
		repeat=n*n
	):
		if (mode == "GL" or mode == "PU") and all(a[i] == 0 for i in range(n)):
			continue
		#if hash(a) % 100000 == 0:
		#	print(a)
		A = [[] for i in range(n)]
		for i in range(n):
			A[i] = [a[n*i+j] for j in range(n)]
		if orthogonal(A):
			count += 1
			print(A)#,"is orthogonal number ",count)
	print(count)

# listPU(n) #with n=3, none are orthogonal!?
# raise SystemExit

#PU23:
#n = 2
#p = 3
#mode = "PU"
# for mylen in range(3,4):
#     for word in itertools.product((0,1),repeat=mylen):
#         if word[0] == 0:
#             PUcomplexityOf(word,n,p) #this includes 0^t for t=0,1,2,3,6,7; not 8,9,10,11,12,13;
# PU_2(F_3) is the smallest projective unitary group in the sense that "projective" makes a (nontrivial) difference.
# It does not distinguish "unitary" from "orthogonal" however.
#END PU23
# print("Hello")
# raise SystemExit

for mylen in range(1,8):
	for word in itertools.product((0,1),repeat=mylen):
		if word[0] == 0:
			complexityOf(word)

exit()
GLcount = 0
for a in itertools.product((i for i in range(p)),repeat=n*n):
	if hash(a) % 10000 == 0:
		print(a)
	A = [[] for i in range(n)]
	for i in range(n):
		A[i] = [a[n*i+j] for j in range(n)]
	P = A
	#print("\nA:",P)
	for pow in range(1,p**n):# the upper limit here depends on n. For n=3, range(1,8) works. For n=4, range(1,16) works but range(1,15) doesn't
	#The order of GL_3(F_2) is 168 and of GL_4(F_2) is 8!/2=20,160. For GL_5(F_2) this is too slow.
		if P == Id:
			#print("The order of",A,"is",pow)
			GLcount += 1
			break
		P = mul(A,P)
		#print("Power:",P)
print(GLcount)