# PanelMaster

Flask Application to manage gene panels

### Requirements
  * docker

### Run on production

To run the application you need to start the following container specified at ``docker-compose.yaml``:
  * panel_master

First, make sure that all volumes from from ``panel_master`` are available. Modify the paths of the local mounted volumes (underlined) as needed:
  - <u>/home/bdelolmo/PANELS_DB/</u>:/app/panels_db
  - <u>/home/bdelolmo/PANELS_DB/data</u>:/app/data


Then, modify the ``ports`` parameter and the ``FLASK_RUN_HOST`` environment variable as needed.

```
version: '3.7'
services:
  panel_master:
      build: .
      ports:
        - 8000:8000
      volumes:
        - .:/app
        - /home/bdelolmo/PANELS_DB/:/app/panels_db
        - /home/bdelolmo/PANELS_DB/data:/app/data
      environment:
        FLASK_ENV: development
        APP_PORT: "8000"
        FLASK_RUN_HOST: "172.16.78.81:8000"
```
## Front-end styling

The UI uses Tailwind CSS (v4). The compiled stylesheet `app/wizard/static/css/tailwind.css` is committed;
rebuild it after changing templates or `app/wizard/tailwind/input.css` with the
[standalone Tailwind CLI](https://github.com/tailwindlabs/tailwindcss/releases) (no Node needed):

    TAILWIND_BIN=/path/to/tailwindcss app/wizard/tailwind/build.sh

All JS/CSS dependencies are vendored in `app/wizard/static/vendor/` (no CDNs).
