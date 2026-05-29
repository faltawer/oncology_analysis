# Adding a New Figure to the Oncology Analysis Dashboard

This guide explains how to add a new figure to the Oncology Analysis Dashboard.

## Steps to Add a New Figure

1. **Create the Figure Function**
   - Implement your new figure function in the appropriate module under the `functions/figures/` directory.
   - Ensure your function accepts `database` and `options` parameters.

2. **Import the Function**
   - Add an import statement for your new function at the top of the `functions_st.py` file:
     ```python
     from functions.figures.your_module import your_new_figure_function
     ```

3. **Create Options Function**
   - In `functions_st.py`, create a new function to define the options for your figure. Name it `your_new_figure_options`:
     ```python
     def your_new_figure_options(columns, i):
         args = {
             "name": st.header(f"{number[i]}: Your New Figure"),
             # Add any specific options for your figure
             "option1": st.selectbox("Option 1", ["Choice1", "Choice2"], key=f"{i}_your_new_figure_option1"),
             "option2": st.number_input("Option 2", 0, 100, 50, key=f"{i}_your_new_figure_option2"),
             "options": {}
         }
         args = additionnal_options(args, "Your New Figure", i)
         return {
             "function": your_new_figure_function,
             "arguments": args
         }
     ```

4. **Update `get_function_options`**
   - In the `get_function_options` function, add a new elif statement for your figure:
     ```python
     elif name == "Your New Figure":
         return your_new_figure_options(columns, i)
     ```

5. **Add to `function_names`**
   - In the `function_names` function, add your figure name to the list:
     ```python
     function_names = [
         # ... existing entries ...
         "Your New Figure",
         # ... other entries ...
     ]
     ```

6. **Test Your Addition**
   - Run the Streamlit app and verify that your new figure appears in the dropdown menu.
   - Test the figure generation with various options to ensure it works correctly.

## Best Practices

- Follow the naming conventions used in the existing code.
- Ensure all user inputs are properly handled and validated.
- Use meaningful keys for Streamlit widgets to avoid conflicts.
- Add appropriate error handling in your figure function.
- Consider adding a brief description or tooltip for your new figure option.

## Troubleshooting

- If your figure doesn't appear, double-check the import statement and function names.
- Ensure all required dependencies for your new figure are installed.
- Check the Streamlit console for any error messages.

By following these steps, you should be able to successfully add a new figure to the Oncology Analysis Dashboard.