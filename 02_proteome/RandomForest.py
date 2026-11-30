import pandas as pd
import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import cross_val_score
from sklearn.preprocessing import StandardScaler
import matplotlib.pyplot as plt

# 1. 读取数据
df = pd.read_excel("MS/MII卵子质谱adjusted.xlsx", index_col=0)

# 2. 筛选样本
exosome_cols = [col for col in df.columns if col.startswith("Exosome")]
old_cols     = [col for col in df.columns if col.startswith("Old")]
young_cols   = [col for col in df.columns if col.startswith("Young")]

# 3. 构造训练数据
X_train = df[old_cols + young_cols].T  # 样本为行，基因为列
y_train = [1] * len(old_cols) + [0] * len(young_cols)

# 4. 构造测试数据（Exosome）
X_test = df[exosome_cols].T  # 样本为行，基因为列
X_train.columns = X_train.columns.astype(str)
X_test.columns = X_test.columns.astype(str)

# 5. 标准化（推荐）
scaler = StandardScaler()
X_train_scaled = scaler.fit_transform(X_train)
X_test_scaled  = scaler.transform(X_test)

#%%
from sklearn.model_selection import GridSearchCV
# 参数网格
param_grid = {
    'n_estimators': [50, 100, 200],
    'max_depth': [3, 5, 10, None],
    'min_samples_split': [2, 5],
    'min_samples_leaf': [1, 2, 4]
}

# 初始化基础模型
rf = RandomForestClassifier(random_state=66)

# 使用 GridSearchCV 搜索最佳参数
grid_search = GridSearchCV(estimator=rf, param_grid=param_grid,
                           cv=5, scoring='roc_auc', n_jobs=-1, verbose=1)

# 拟合模型
grid_search.fit(X_train_scaled, y_train)

# 获取最佳模型
clf = grid_search.best_estimator_
print("最佳参数组合：", grid_search.best_params_)
# 最佳参数组合： {'max_depth': 3, 'min_samples_leaf': 1, 'min_samples_split': 2, 'n_estimators': 50}

#%%
from sklearn.metrics import accuracy_score, confusion_matrix, ConfusionMatrixDisplay, classification_report

# 使用训练集做预测
y_pred = clf.predict(X_train_scaled)

# 1. 准确率
acc = accuracy_score(y_train, y_pred)
print(f"\n✅ 训练集准确率 (Accuracy): {acc:.2f}")

# 2. 混淆矩阵
cm = confusion_matrix(y_train, y_pred)
print("\n🧱 混淆矩阵:")
print(cm)

# 3. 更详细的分类报告（含precision, recall, f1-score）
print("\n📋 分类报告:")
print(classification_report(y_train, y_pred))

# 4. 可视化混淆矩阵
plt.figure(figsize=(2, 2))
disp = ConfusionMatrixDisplay(confusion_matrix=cm, display_labels=["Young", "Old"])
disp.plot(cmap="Blues")
plt.title("Confusion Matrix")
plt.savefig("E:/南大打工/骆阳/衰老_rescue/proteomics_diagram/confusion_matrix.png", dpi=600)
plt.savefig("E:/南大打工/骆阳/衰老_rescue/proteomics_diagram/confusion_matrix.pdf", dpi=300)
plt.savefig("E:/南大打工/骆阳/衰老_rescue/proteomics_diagram/confusion_matrix.eps", dpi=300)

plt.show()


#%%
# 8. 对 Exosome 样本进行预测
probs = clf.predict_proba(X_test_scaled)[:, 1]  # 预测属于“Old”类别的概率
exosome_result = pd.DataFrame({
    "Sample": X_test.index,
    "Predicted_Old_Probability": probs
})
print("\n预测结果:")
print(exosome_result)

#%%
# 8. 对 train 样本进行预测
probs = clf.predict_proba(X_train_scaled)[:, 1]  # 预测属于“Old”类别的概率
train_result = pd.DataFrame({
    "Sample": X_train.index,
    "Predicted_Old_Probability": probs
})
print("\n预测结果:")
print(train_result)

#%%
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde

# 确保有你前面生成的 all_results：
# 加入标签列（根据 y_train）
train_result["Label"] = ["Old" if y == 1 else "Young" for y in y_train]
exosome_result["Label"] = "Exosome"
all_results = pd.concat([train_result, exosome_result], ignore_index=True)

# 分组设定
groups = ["Young", "Exosome", "Old"]  # 控制画图顺序
colors = {
    "Old": "#D55E00",
    "Young": "#0072B2",
    "Exosome": "#009E73"
}
y_levels = {
    "Young": 2,
    "Exosome": 1,
    "Old": 0
}

plt.figure(figsize=(4, 3))
x_range = np.linspace(0, 1.1, 500)

groups = ["Young", "Exosome", "Old"]
colors = {
    "Old": "#D55E00",
    "Young": "#0072B2",
    "Exosome": "#009E73"
}

# 将 y 坐标均分为三段（高度 1.0）
num_groups = len(groups)
total_height = 1.0
group_height = total_height / num_groups

ytick_pos = []
ytick_labels = []

for i, group in enumerate(groups):
    values = all_results.loc[all_results["Label"] == group, "Predicted_Old_Probability"].values
    if len(values) < 2:
        continue
    kde = gaussian_kde(values, bw_method=0.4)
    density = kde(x_range)
    # 每组底部固定为等距起点，密度限制在组内最大高度 group_height
    base_y = i * group_height
    max_density = np.max(density)
    density_scaled = density / max_density * (group_height*0.9)  # 避免贴顶
    # 画填充山体
    plt.fill_between(x_range, base_y, base_y + density_scaled,
                     color=colors[group], alpha=0.6)
    # 添加每个样本小点
    y_scatter = np.full_like(values, base_y)
    plt.scatter(values, y_scatter, color=colors[group],
                s=10, edgecolor="black", linewidth=0.5, alpha=0.5, zorder=10)
    # 记录 ytick 信息
    ytick_pos.append(base_y + group_height / 2)
    ytick_labels.append(group)

# 设置轴和标签
plt.yticks(ytick_pos, ytick_labels,fontsize=7,fontname='Arial')
plt.xticks(fontsize=7,fontname='Arial')
plt.xlabel("Predicted Probability", fontsize=7,fontname='Arial')
plt.title("Oocyte MII Proteomics",fontsize=9,fontname='Arial')
plt.xlim(0, 1.1)
plt.ylim(-0.05, 1.0)
plt.grid(alpha=0.2, axis='x')
plt.tight_layout(pad=0.2)
plt.savefig("E:/南大打工/骆阳/衰老_rescue/proteomics_diagram/protein_MII_rescue.png", dpi=600)
plt.savefig("figs/MS/protein_MII_rescue.pdf", dpi=300)
plt.savefig("E:/南大打工/骆阳/衰老_rescue/proteomics_diagram/protein_MII_rescue.eps", dpi=300)
plt.show()

