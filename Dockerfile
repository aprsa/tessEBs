# syntax=docker/dockerfile:1

# Where the portal's code comes from (see docker-compose.yaml for the defaults):
#   TESSEBS_SOURCE=git    TESSEBS_REF of TESSEBS_REMOTE (production: main on github)
#   TESSEBS_SOURCE=local  the local checkout as it is, uncommitted changes included (development)
ARG TESSEBS_SOURCE=git

FROM scratch AS source-local
COPY . /

FROM scratch AS source-git
ARG TESSEBS_REMOTE=https://github.com/aprsa/tessEBs.git
ARG TESSEBS_REF=main
# fetched afresh whenever the branch moves:
ADD ${TESSEBS_REMOTE}#${TESSEBS_REF} /

FROM source-${TESSEBS_SOURCE} AS source

# Use an official Python runtime as a parent image
FROM python:3.14-trixie

# Update pip to latest:
RUN pip install --upgrade pip

# Install the pinned packages that the portal needs; this layer is rebuilt only
# when requirements.txt changes:
COPY --from=source /requirements.txt /tmp/requirements.txt
RUN pip install --no-cache-dir -r /tmp/requirements.txt

# BokehJS ships with the bokeh package; link it to a fixed path that uWSGI serves
# as /static/bokeh (see docker-compose.yaml), so the JS always matches the package:
RUN ln -s "$(python -c 'import bokeh, os; print(os.path.join(os.path.dirname(bokeh.__file__), "server", "static", "js"))')" /opt/bokehjs

# The same for the styles and scripts of Django's admin, as /static/admin:
RUN ln -s "$(python -c 'import django, os; print(os.path.join(os.path.dirname(django.__file__), "contrib", "admin", "static", "admin"))')" /opt/djangoadmin

# Set environment variables
ENV PYTHONUNBUFFERED=1

# The TESS EB portal; the image holds no secrets, docker compose passes the
# settings from .env to the container when it starts:
COPY --from=source / /srv/www/tessEBs

# uWSGI listens on port 8080:
EXPOSE 8080
