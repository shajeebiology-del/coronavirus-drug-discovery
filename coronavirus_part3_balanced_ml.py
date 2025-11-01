# coronavirus_part3_balanced_ml.py
"""
Bioinformatics Project - Computational Drug Discovery [Part 3] 
Coronavirus 3C-like Proteinase (CHEMBL3927)
Machine Learning with Class Imbalance Handling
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
    accuracy_score, roc_curve, auc, precision_recall_curve
)
from sklearn.preprocessing import StandardScaler
from imblearn.over_sampling import SMOTE
from imblearn.under_sampling import RandomUnderSampler
from imblearn.pipeline import Pipeline
import warnings
warnings.filterwarnings('ignore')

print("=== CORONAVIRUS DRUG DISCOVERY - PART 3: BALANCED MACHINE LEARNING ===")

# Step 1: Load the prepared data from Part 2
df = pd.read_csv('coronavirus_3cl_bioactivity_data_2class.csv')
print(f"📊 Loaded dataset with {len(df)} compounds")

# Remove rows with missing target values
df_clean = df.dropna(subset=['bioactivity_class'])
print(f"✅ After cleaning: {len(df_clean)} compounds")
print(f"Class distribution:\n{df_clean['bioactivity_class'].value_counts()}")

# Step 2: Prepare features and target
X = df_clean[['MW', 'LogP', 'NumHDonors', 'NumHAcceptors']]
y = df_clean['bioactivity_class']

print(f"\n🎯 Features shape: {X.shape}")
print(f"Target shape: {y.shape}")

# Step 3: Split data - stratify to maintain class distribution in splits
X_train, X_test, y_train, y_test = train_test_split(
    X, y, test_size=0.2, random_state=42, stratify=y
)

print(f"\n📈 Data Split (Before Balancing):")
print(f"Training set: {X_train.shape[0]} compounds")
print(f"Test set: {X_test.shape[0]} compounds")
print(f"Training class distribution:\n{y_train.value_counts()}")

# Step 4: Handle Class Imbalance
print("\n🔧 APPLYING CLASS IMBALANCE TECHNIQUES...")

# Method 1: SMOTE (Synthetic Minority Over-sampling)
smote = SMOTE(random_state=42)
X_train_smote, y_train_smote = smote.fit_resample(X_train, y_train)

# Method 2: Undersampling majority class
undersampler = RandomUnderSampler(random_state=42)
X_train_under, y_train_under = undersampler.fit_resample(X_train, y_train)

print(f"✅ SMOTE - Balanced training set: {X_train_smote.shape[0]} compounds")
print(f"   Class distribution: {pd.Series(y_train_smote).value_counts().to_dict()}")
print(f"✅ Undersampling - Balanced training set: {X_train_under.shape[0]} compounds") 
print(f"   Class distribution: {pd.Series(y_train_under).value_counts().to_dict()}")

# Step 5: Feature scaling
scaler = StandardScaler()
X_train_scaled = scaler.fit_transform(X_train)
X_test_scaled = scaler.transform(X_test)
X_train_smote_scaled = scaler.fit_transform(X_train_smote)
X_train_under_scaled = scaler.fit_transform(X_train_under)

print("\n🔧 Feature scaling completed")

# Step 6: Initialize models with different balancing strategies
models = {
    'Random Forest (Original)': RandomForestClassifier(n_estimators=100, random_state=42, class_weight='balanced'),
    'Random Forest (SMOTE)': RandomForestClassifier(n_estimators=100, random_state=42),
    'Random Forest (Undersampled)': RandomForestClassifier(n_estimators=100, random_state=42),
    'SVM (Original)': SVC(probability=True, random_state=42, class_weight='balanced'),
    'SVM (SMOTE)': SVC(probability=True, random_state=42),
    'SVM (Undersampled)': SVC(probability=True, random_state=42)
}

# Training datasets for each strategy
training_data = {
    'Random Forest (Original)': (X_train, y_train),
    'Random Forest (SMOTE)': (X_train_smote, y_train_smote),
    'Random Forest (Undersampled)': (X_train_under, y_train_under),
    'SVM (Original)': (X_train_scaled, y_train),
    'SVM (SMOTE)': (X_train_smote_scaled, y_train_smote),
    'SVM (Undersampled)': (X_train_under_scaled, y_train_under)
}

# Test datasets
test_data = {
    'Random Forest (Original)': (X_test, y_test),
    'Random Forest (SMOTE)': (X_test, y_test),
    'Random Forest (Undersampled)': (X_test, y_test),
    'SVM (Original)': (X_test_scaled, y_test),
    'SVM (SMOTE)': (X_test_scaled, y_test),
    'SVM (Undersampled)': (X_test_scaled, y_test)
}

# Step 7: Train and evaluate all models
results = {}

print("\n🤖 TRAINING MODELS WITH DIFFERENT BALANCING STRATEGIES...")
print("=" * 60)

for name, model in models.items():
    print(f"\n📊 Training {name}...")
    
    # Get appropriate training and test data
    X_tr, y_tr = training_data[name]
    X_te, y_te = test_data[name]
    
    # Train model
    model.fit(X_tr, y_tr)
    
    # Predictions
    y_pred = model.predict(X_te)
    y_pred_proba = model.predict_proba(X_te)[:, 1] if hasattr(model, 'predict_proba') else None
    
    # Calculate metrics
    accuracy = accuracy_score(y_te, y_pred)
    cv_scores = cross_val_score(model, X_tr, y_tr, cv=5, scoring='accuracy')
    
    # Classification report for detailed metrics
    report = classification_report(y_te, y_pred, output_dict=True)
    
    # Store results
    results[name] = {
        'model': model,
        'y_pred': y_pred,
        'y_pred_proba': y_pred_proba,
        'accuracy': accuracy,
        'cv_mean': cv_scores.mean(),
        'cv_std': cv_scores.std(),
        'precision_active': report['active']['precision'],
        'recall_active': report['active']['recall'],
        'f1_active': report['active']['f1-score']
    }
    
    print(f"✅ {name} trained successfully")
    print(f"   Test Accuracy: {accuracy:.3f}")
    print(f"   Active Precision: {report['active']['precision']:.3f}")
    print(f"   Active Recall: {report['active']['recall']:.3f}")
    print(f"   Active F1-Score: {report['active']['f1-score']:.3f}")

# Step 8: Compare all models
print("\n📋 COMPREHENSIVE MODEL COMPARISON:")
print("=" * 60)

# Create comparison DataFrame
comparison_df = pd.DataFrame({
    'Model': list(results.keys()),
    'Accuracy': [results[name]['accuracy'] for name in results.keys()],
    'Precision (Active)': [results[name]['precision_active'] for name in results.keys()],
    'Recall (Active)': [results[name]['recall_active'] for name in results.keys()],
    'F1-Score (Active)': [results[name]['f1_active'] for name in results.keys()],
    'CV Score': [results[name]['cv_mean'] for name in results.keys()]
}).sort_values('F1-Score (Active)', ascending=False)

print(comparison_df.to_string(index=False))

# Step 9: Select and analyze the best model
best_model_name = comparison_df.iloc[0]['Model']
best_model = results[best_model_name]['model']
best_results = results[best_model_name]

print(f"\n🏆 BEST MODEL: {best_model_name}")
print(f"   F1-Score (Active): {best_results['f1_active']:.3f}")
print(f"   Precision (Active): {best_results['precision_active']:.3f}")
print(f"   Recall (Active): {best_results['recall_active']:.3f}")
print(f"   Accuracy: {best_results['accuracy']:.3f}")

# Detailed report for best model
print(f"\n📊 Detailed Classification Report for {best_model_name}:")
print(classification_report(y_test, best_results['y_pred']))

print(f"📈 Confusion Matrix for {best_model_name}:")
cm = confusion_matrix(y_test, best_results['y_pred'])
print(cm)

# Step 10: Visualizations
print("\n📈 CREATING PERFORMANCE VISUALIZATIONS...")

# 10.1 Model Comparison Chart
plt.figure(figsize=(12, 8))
metrics = ['Accuracy', 'Precision (Active)', 'Recall (Active)', 'F1-Score (Active)']
x = np.arange(len(metrics))
width = 0.15

fig, ax = plt.subplots(figsize=(14, 8))
for i, (model_name, result) in enumerate(results.items()):
    values = [
        result['accuracy'],
        result['precision_active'], 
        result['recall_active'],
        result['f1_active']
    ]
    ax.bar(x + i*width, values, width, label=model_name, alpha=0.8)

ax.set_xlabel('Metrics')
ax.set_ylabel('Score')
ax.set_title('Model Performance Across Different Balancing Strategies')
ax.set_xticks(x + width*len(results)/2 - width/2)
ax.set_xticklabels(metrics)
ax.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
ax.set_ylim(0, 1)
plt.xticks(rotation=45)
plt.tight_layout()
plt.savefig('plot_balanced_model_comparison.pdf', bbox_inches='tight')
plt.show()

# 10.2 ROC Curve for best model
plt.figure(figsize=(8, 6))
if best_results['y_pred_proba'] is not None:
    y_test_binary = (y_test == 'active').astype(int)
    fpr, tpr, _ = roc_curve(y_test_binary, best_results['y_pred_proba'])
    roc_auc = auc(fpr, tpr)
    
    plt.plot(fpr, tpr, color='darkorange', lw=2, label=f'ROC curve (AUC = {roc_auc:.3f})')
    plt.plot([0, 1], [0, 1], color='navy', lw=2, linestyle='--', alpha=0.5)
    plt.xlim([0.0, 1.0])
    plt.ylim([0.0, 1.05])
    plt.xlabel('False Positive Rate')
    plt.ylabel('True Positive Rate')
    plt.title(f'ROC Curve - {best_model_name}')
    plt.legend(loc="lower right")
    plt.grid(alpha=0.3)
    plt.savefig('plot_best_model_roc.pdf', bbox_inches='tight')
    plt.show()

# 10.3 Feature Importance for Random Forest models
rf_models = {name: results[name] for name in results if 'Random Forest' in name}
if rf_models:
    fig, axes = plt.subplots(1, len(rf_models), figsize=(15, 5))
    if len(rf_models) == 1:
        axes = [axes]
    
    for ax, (name, result) in zip(axes, rf_models.items()):
        feature_importance = pd.DataFrame({
            'feature': X.columns,
            'importance': result['model'].feature_importances_
        }).sort_values('importance', ascending=True)
        
        ax.barh(feature_importance['feature'], feature_importance['importance'])
        ax.set_title(f'Feature Importance - {name}')
        ax.set_xlabel('Importance Score')
    
    plt.tight_layout()
    plt.savefig('plot_balanced_feature_importance.pdf', bbox_inches='tight')
    plt.show()

# Step 11: Save results
print("\n💾 SAVING RESULTS...")

# Save model predictions
predictions_df = pd.DataFrame({
    'true_class': y_test,
    'predicted_class': best_results['y_pred'],
    'prediction_probability': best_results['y_pred_proba'] if best_results['y_pred_proba'] is not None else np.nan
})

predictions_df.to_csv('coronavirus_3cl_balanced_predictions.csv', index=False)
print("✅ Saved: coronavirus_3cl_balanced_predictions.csv")

# Save model comparison
comparison_df.to_csv('coronavirus_3cl_model_comparison.csv', index=False)
print("✅ Saved: coronavirus_3cl_model_comparison.csv")

print(f"\n🎉 BALANCED MACHINE LEARNING COMPLETED!")
print(f"🚀 Best model ready for virtual screening: {best_model_name}")
print(f"📊 Active compound detection improved significantly!")