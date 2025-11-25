#!/usr/bin/env python3

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.transforms as transforms

# ---------------------------
# Data (transposed)
# ---------------------------
data = np.array([
    [0,      0.0146, 0.6663, 0.6109],
    [0,      0.0008, 0.2826, 0.6319],
    [0,      0.0015, 0.3969, 0.6212]
]).T   # shape = (4 bins, 3 metrics)

# ---------------------------
# Labels
# ---------------------------
x_labels = ["0–0.005", "0.005–0.01", "0.01–0.02", "0.02–0.03"]
x = np.arange(data.shape[0])

# Colors in requested order
colors = {
    "Precision": "#1f77b4",  # blue
    "Recall":    "#ff7f0e",  # orange
    "F1":        "#2ca02c"   # green
}

metric_names = ["Precision", "Recall", "F1"]

# ---------------------------
# Plot
# ---------------------------
plt.figure(figsize=(7, 5))

for i, name in enumerate(metric_names):
    plt.plot(
        x, data[:, i],
        marker='o',
        linewidth=2,
        markersize=6,
        color=colors[name],
        label=name,
        alpha=0.9
    )

# X ticks
plt.xticks(x, x_labels, rotation=15, ha='right', fontsize=15)

# --- Shift x labels right ---
fig = plt.gcf()
ax = plt.gca()
dx = 24/ 72.0   # shift by 6 points (increase for more)
offset = transforms.ScaledTranslation(dx, 0, fig.dpi_scale_trans)

for label in ax.get_xticklabels():
    label.set_transform(label.get_transform() + offset)

# Y ticks
plt.ylim(0, 1.0)
plt.yticks(fontsize=15)

# Labels, title, legend
plt.ylabel("Value", fontsize=15)
plt.title("COLO829 DRAGEN HS 500x", fontsize=18)
plt.xlabel("VAF bin", fontsize=15)
plt.grid(alpha=0.3)
plt.legend(loc="upper left", fontsize=15)

plt.tight_layout()
plt.savefig("colo.png", dpi=300)
plt.show()
