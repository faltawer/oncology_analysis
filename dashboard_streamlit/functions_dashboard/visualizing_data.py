import pandas as pd
import streamlit as st


def visualizing_data(self, database):
    st.markdown("""---""")
    self.header('Data Visualization')

    options = database.options
    patients_data = database.get_patients_data()
    patients_data = patients_data[patients_data['Group'].isin(options['groups'])]

    col1, col2 = st.columns([0.7, 0.3])
    subset_population = col1.multiselect("Patient", list(patients_data.Patient.unique()),
                                         default=patients_data.Patient[0],
                                         key=f"Another_subset")

    subset_map = col2.selectbox("Map", [None] + list(
        patients_data[patients_data['Patient'].isin(subset_population)].Map.unique()),
                                key=f"Another_dsubset")

    try:
        subset_session = options['visits']
        metadata = patients_data[
            (patients_data['Patient'].isin(subset_population)) & (
                    (patients_data['Map'] == subset_map) | pd.isna(subset_map)) & (
                patients_data['Session'].isin(subset_session))]
    except:
        metadata = patients_data[
            (patients_data['Patient'].isin(subset_population)) & (
                    (patients_data['Map'] == subset_map) | pd.isna(subset_map))]

    metadata = metadata.dropna(how='all', axis=1)


    st.dataframe(metadata)

    # if not metadata.empty:
    #     init_streamlit_comm()
    #
    #     # Get an instance of pygwalker's renderer. You should cache this instance to effectively prevent the growth of in-process memory.
    #     @st.cache_resource
    #     def get_pyg_renderer(df) -> "StreamlitRenderer":
    #         # When you need to publish your app to the public, you should set the debug parameter to False to prevent other users from writing to your chart configuration file.
    #         return StreamlitRenderer(df)
    #
    #     renderer = get_pyg_renderer(metadata)
    #
    #     # Render your data exploration interface. Developers can use it to build charts by drag and drop.
    #     renderer.explorer()
