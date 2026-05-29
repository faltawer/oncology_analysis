# Retrieve the patient data
data = database.get_patients_data(population=population)

# Filter the DataFrames
computed_rano_df = data[(data['Map'] == 'computed RANO no clinic') & (data['Session'] != 'Baseline')]
rano_df = data[(data['Map'] == 'RANO') & (data['Session'] != 'Baseline')].replace({'PsPD': 'PD'})

# Merge the filtered DataFrames on Patient and Session
merged_df = computed_rano_df.merge(rano_df, on=['Patient', 'Session'], suffixes=('_computed', '_rano'))

# Select relevant columns and add a column to indicate if the responses are the same
merged_df = merged_df[['Patient', 'Session', 'Response_computed', 'Response_rano']]
merged_df['Same'] = merged_df['Response_computed'] == merged_df['Response_rano']

# Display the final DataFrame
print(merged_df)

# Calculate the percentage of good responses
good_responses = merged_df['Same'].sum()
percentage_good_responses = (good_responses / len(merged_df)) * 100

print(f"Percentage of good responses: {percentage_good_responses:.1f}%\nMRI analyze:(n={len(merged_df)})")
# Create a pie chart
labels = ['Matched Responses', 'Discordant Responses']
sizes = [percentage_good_responses, 100 - percentage_good_responses]
plt.figure(figsize=(8, 6))
plt.pie(sizes, labels=labels, autopct='%1.1f%%')
plt.title(f'Percentage of matched responses (Intern/RANO)\nMRI analyze (n={len(merged_df)})')
plt.axis('equal')  # Equal aspect ratio ensures that pie is drawn as a circle.

plt.text(0,-1.2,'PsPD was change with PD')
# Show the pie chart
plt.show()
