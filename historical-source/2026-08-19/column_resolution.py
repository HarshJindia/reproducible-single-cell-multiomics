def find_column(columns, choices):
    lookup = {str(column).strip().lower(): column for column in columns}
    for choice in choices:
        if choice.lower() in lookup:
            return lookup[choice.lower()]
    return None
