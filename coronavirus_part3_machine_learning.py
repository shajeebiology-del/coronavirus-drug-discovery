# coronavirus_part3_machine_learning.py
"""
Bioinformatics Project - Computational Drug Discovery [Part 3] 
Coronavirus 3C-like Proteinase (CHEMBL3927)
Machine Learning Model Building

Fixed version with NaN handling
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.model_selection import train_test_split, cross_val_score
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from sklearn.metrics import (
    classification_report, confusion_matrix, 
    accuracy_score, roc_curve, auc
)
from sklearn.preprocessing import StandardScaler
import warnings
warnings.filterwarnings('ignore')

print("=== CORONAVIRUS DRUG DISCOVERY - PART 3: MACHINE LEARNING ===")

# Step 1: Load the prepared data from Part 2
df = pd.read_csv('coronavirus_3cl_bioactivity_data_2class.csv')
print(f"📊 Loaded dataset with {len(df)} compounds")
print(f"Class distribution:\n{df['bioactivity_class'].value_counts()}")

# Step 2: Data Cleaning - Check for and remove NaN values
print(f"\n🔍 DATA QUALITY CHECK:")
print(f"Initial dataset shape: {df.shape}")
print("\nMissing values before cleaning:")
print(df[['MW', 'LogP', 'NumHDonors', 'NumHAcceptors', 'bioactivity_class']].isna().sum())

# Remove rows with any NaN values in features or target
df_clean = df.dropna(subset=['MW', 'LogP', 'NumHDonors', 'NumHAcceptors', 'bioactivity_class'])
print(f"\n✅ After cleaning: {len(df_clean)} compounds")
print(f"Class distribution after cleaning:\n{df_clean['bioactivity_class'].value_counts()}")

# Step 3: Prepare features and target
X = df_clean[['MW', 'LogP', 'NumHDonors', 'NumHAcceptors']]
y = df_clean['bioactivity_class']

print(f"\n🎯 Features shape: {X.shape}")
print(f"Target shape: {y.shape}")
print(f"Features used: {list(X.columns)}")

# Step 4: Split data into training and test sets
X_train, X_test, y_train, y_test = train_test_split(
    X, y, test_size=0.2, random_state=42, stratify=y
)

print(f"\n📈 Data Split:")
print(f"Training set: {X_train.shape[0]} compounds")
print(f"Test set: {X_test.shape[0]} compounds")
print(f"Training class distribution:\n{y_train.value_counts()}")

# Step 5: Feature scaling (important for SVM)
scaler = StandardScaler()
X_train_scaled = scaler.fit_transform(X_train)
X_test_scaled = scaler.transform(X_test)

print("\n🔧 Feature scaling completed")

# Step 6: Initialize models
models = {
    'Random Forest': RandomForestClassifier(n_estimators=100, random_state=42),
    'SVM': SVC(probability=True, random_state=42)
}

# Step 7: Train and evaluate models
results = {}

print("\n🤖 TRAINING MACHINE LEARNING MODELS...")
print("=" * 50)

for name, model in models.items():
    print(f"\n📊 Training {name}...")
    
    # Use scaled data for SVM, original for Random Forest
    if name == 'SVM':
        X_tr = X_train_scaled
        X_te = X_test_scaled
    else:
        X_tr = X_train
        X_te = X_test
    
    # Train model
    model.fit(X_tr, y_train)
    
    # Predictions
    y_pred = model.predict(X_te)
    y_pred_proba = model.predict_proba(X_te)[:, 1] if hasattr(model, 'predict_proba') else None
    
    # Calculate metrics
    accuracy = accuracy_score(y_test, y_pred)
    cv_scores = cross_val_score(model, X_tr, y_train, cv=5, scoring='accuracy')
    
    # Store results
    results[name] = {
        'model': model,
        'y_pred': y_pred,
        'y_pred_proba': y_pred_proba,
        'accuracy': accuracy,
        'cv_mean': cv_scores.mean(),
        'cv_std': cv_scores.std()
    }
    
    print(f"✅ {name} trained successfully")
    print(f"   Test Accuracy: {accuracy:.3f}")
    print(f"   Cross-validation: {cv_scores.mean():.3f} ± {cv_scores.std():.3f}")

# Step 8: Detailed Model Evaluation
print("\n📋 DETAILED MODEL PERFORMANCE:")
print("=" * 50)

for name, result in results.items():
    print(f"\n🎯 {name} Performance:")
    print(f"Accuracy: {result['accuracy']:.3f}")
    print(f"Cross-validation: {result['cv_mean']:.3f} ± {result['cv_std']:.3f}")
    
    # Classification report
    print("\nClassification Report:")
    print(classification_report(y_test, result['y_pred']))
    
    # Confusion matrix
    cm = confusion_matrix(y_test, result['y_pred'])
    print("Confusion Matrix:")
    print(cm)

# Step 9: Visualization of Results
print("\n📈 CREATING PERFORMANCE VISUALIZATIONS...")

# 9.1 Model Comparison
plt.figure(figsize=(10, 6))
models_list = list(results.keys())
accuracies = [results[name]['accuracy'] for name in models_list]
cv_means = [results[name]['cv_mean'] for name in models_list]
cv_stds = [results[name]['cv_std'] for name in models_list]

x = np.arange(len(models_list))
width = 0.35

fig, ax = plt.subplots(figsize=(10, 6))
bars1 = ax.bar(x - width/2, accuracies, width, label='Test Accuracy', alpha=0.8)
bars2 = ax.bar(x + width/2, cv_means, width, label='CV Accuracy', yerr=cv_stds, alpha=0.8, capsize=5)

ax.set_xlabel('Models')
ax.set_ylabel('Accuracy')
ax.set_title('Model Performance Comparison')
ax.set_xticks(x)
ax.set_xticklabels(models_list)
ax.legend()
ax.set_ylim(0, 1)

# Add value labels on bars
for bar in bars1:
    height = bar.get_height()
    ax.text(bar.get_x() + bar.get_width()/2., height,
            f'{height:.3f}', ha='center', va='bottom')

for bar in bars2:
    height = bar.get_height()
    ax.text(bar.get_x() + bar.get_width()/2., height,
            f'{height:.3f}', ha='center', va='bottom')

plt.tight_layout()
plt.savefig('plot_model_comparison.pdf', bbox_inches='tight')
plt.show()

# 9.2 ROC Curves (for models with probability)
plt.figure(figsize=(8, 6))
for name, result in results.items():
    if result['y_pred_proba'] is not None:
        # Convert labels to binary (active=1, inactive=0)
        y_test_binary = (y_test == 'active').astype(int)
        fpr, tpr, _ = roc_curve(y_test_binary, result['y_pred_proba'])
        roc_auc = auc(fpr, tpr)
        plt.plot(fpr, tpr, lw=2, label=f'{name} (AUC = {roc_auc:.3f})')

plt.plot([0, 1], [0, 1], color='navy', lw=2, linestyle='--', alpha=0.5)
plt.xlim([0.0, 1.0])
plt.ylim([0.0, 1.05])
plt.xlabel('False Positive Rate')
plt.ylabel('True Positive Rate')
plt.title('Receiver Operating Characteristic (ROC) Curves')
plt.legend(loc="lower right")
plt.grid(alpha=0.3)
plt.savefig('plot_roc_curves.pdf', bbox_inches='tight')
plt.show()

# 9.3 Feature Importance (for Random Forest)
if 'Random Forest' in results:
    rf_model = results['Random Forest']['model']
    feature_importance = pd.DataFrame({
        'feature': X.columns,
        'importance': rf_model.feature_importances_
    }).sort_values('importance', ascending=False)

    plt.figure(figsize=(8, 6))
    sns.barplot(data=feature_importance, x='importance', y='feature', palette='viridis')
    plt.title('Random Forest Feature Importance')
    plt.xlabel('Importance Score')
    plt.tight_layout()
    plt.savefig('plot_feature_importance.pdf', bbox_inches='tight')
    plt.show()
    
    print("\n🔍 Random Forest Feature Importance:")
    print(feature_importance)

# Step 10: Save the best model and results
best_model_name = max(results.keys(), key=lambda x: results[x]['accuracy'])
best_model = results[best_model_name]['model']

print(f"\n🏆 Best Model: {best_model_name}")
print(f"   Test Accuracy: {results[best_model_name]['accuracy']:.3f}")

# Save model predictions
predictions_df = pd.DataFrame({
    'true_class': y_test,
    'predicted_class': results[best_model_name]['y_pred']
})

if results[best_model_name]['y_pred_proba'] is not None:
    predictions_df['prediction_probability'] = results[best_model_name]['y_pred_proba']

predictions_df.to_csv('coronavirus_3cl_model_predictions.csv', index=False)
print("✅ Saved: coronavirus_3cl_model_predictions.csv")

# Save the cleaned dataset
df_clean.to_csv('coronavirus_3cl_bioactivity_data_cleaned.csv', index=False)
print("✅ Saved: coronavirus_3cl_bioactivity_data_cleaned.csv")

# Step 11: Prepare for Part 4 (Virtual Screening)
print("\n🎯 READY FOR PART 4: VIRTUAL SCREENING")
print("=" * 50)
print("Next steps:")
print("1. Use trained model to screen new compound libraries")
print("2. Apply drug-likeness filters (Lipinski's Rule of Five)")
print("3. Identify potential coronavirus drug candidates")
print("4. Prioritize compounds for experimental testing")

print(f"\n💾 Model ready for virtual screening: {best_model_name}")
print(f"📊 Final test accuracy: {results[best_model_name]['accuracy']:.3f}")

print("\n🎉 PART 3 COMPLETED SUCCESSFULLY!")
print("🚀 Ready for Virtual Screening in Part 4!")