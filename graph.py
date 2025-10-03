import matplotlib.pyplot as plt
import numpy as np
import math
import seaborn as sns

sns.set(style="whitegrid")
data = np.genfromtxt("inf.csv", delimiter=",", dtype=np.float32)
x_len = math.floor(math.log(len(data) - 1, 2))
x_grid = np.logspace(0, x_len, x_len + 1, base=2).astype(int)
plt.figure(figsize=(11, 7))
plt.xscale('log', base=2)
plt.yscale('log')
plt.xticks(x_grid) 
sns.lineplot(x=x_grid, y=data[:x_len + 1], marker='o', color='green', label='График среднеквадратической нормы')
plt.legend()
plt.grid(True)
plt.title("График среднеквадратической нормы", fontsize=17)
plt.xlabel("Номер итерации", fontsize=17)
plt.ylabel("Среднеквадратическая норма погрешности", fontsize=17)
plt.savefig("graph.png")
plt.show()