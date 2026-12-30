# Copyright (c) 2026 Younes Tajjiou
from nexus_edge import NexusEdge

grid = [[i / 4, j / 4] for i in range(5) for j in range(5)]
engine = NexusEdge(grid)
selected = [0, 4, 12, 20, 24]
observed = [-0.8, -0.5, -0.15, 0.2, 0.5]
point = engine.select(selected, observed)
print("Next grid index:", point, "Coordinates:", grid[point])
